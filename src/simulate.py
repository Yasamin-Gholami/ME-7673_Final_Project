"""Simulation loop, references, disturbances and performance metrics."""
import numpy as np
from scipy.integrate import solve_ivp
from model import NOMINAL, dynamics, thrusters, T_REV, T_FWD


def constant_ref(ud=1.5, rd=0.3):
    return lambda t: (ud, 0.0, rd, 0.0)


def no_load(t):
    return (0.0, 0.0, 0.0)


def gust_load(t_end, mean, std, corr_time=5.0, seed=0, dt=0.05):
    """Constant load + random gusts (first-order filtered noise with the given
    standard deviation and correlation time), made in advance so the
    simulation is repeatable."""
    rng = np.random.default_rng(seed)
    n = int(t_end / dt) + 2
    a = np.exp(-dt / corr_time)
    g = np.zeros((n, 3))
    for k in range(1, n):
        g[k] = a * g[k - 1] + np.sqrt(1 - a**2) * rng.normal(0, std)
    g += np.asarray(mean, float)
    tt = np.arange(n) * dt
    return lambda t: tuple(np.interp(t, tt, g[:, i]) for i in range(3))


def survey_ref():
    """Lawnmower survey: speed 1.0 -> 1.5 -> 2.0 -> 1.0 m/s with a left and a
    right 180-degree turn at 0.3 rad/s. Changes are smoothed over 2 s."""
    turn = np.pi / 0.3
    u_steps = [(15, 0.5), (40, 0.5), (60, -1.0)]               # (time, change)
    r_steps = [(20, 0.3), (20 + turn, -0.3), (45, -0.3), (45 + turn, 0.3)]

    def smooth(t, steps, T=2.0):
        val = der = 0.0
        for t0, dv in steps:
            s = np.clip((t - t0) / T, 0, 1)
            val += dv * (0.5 - 0.5 * np.cos(np.pi * s))
            if 0 < s < 1:
                der += dv * 0.5 * np.pi / T * np.sin(np.pi * s)
        return val, der

    def ref(t):
        u, du = smooth(t, u_steps)
        r, dr = smooth(t, r_steps)
        return 1.0 + u, du, r, dr
    return ref


def simulate(ctrl, boat=NOMINAL, w0=(0.0, 0.0, 0.0), t_end=20.0, ref=None,
             load=no_load, limits=(T_REV, T_FWD), dt=0.01):
    """Simulate the 6-DOF boat + controller.
    w0 = starting (u, v, r); heave, roll and pitch start at rest.
    load(t) = (surge force, sway force, yaw moment) from the environment.
    State = [eta (6), nu (6), controller states]."""
    ref = ref or constant_ref()
    nu0 = np.array([w0[0], w0[1], 0.0, 0.0, 0.0, w0[2]])

    def rhs(t, s):
        eta, nu, z = s[:6], s[6:12], s[12:]
        cmd = ctrl.command(t, eta, nu, z, ref)
        tau_u, tau_r, _, _ = thrusters(*cmd, limits)
        lu, lv, lr = load(t)
        eta_dot, nu_dot = dynamics(boat, eta, nu, tau_u, tau_r, np.array([lu, lv, 0, 0, 0, lr]))
        return [*eta_dot, *nu_dot, *ctrl.update(t, eta, nu, z, ref, cmd, (tau_u, tau_r))]

    s0 = [0.0] * 6 + list(nu0) + list(ctrl.start(nu0, ref))
    t = np.round(np.arange(0, t_end + dt / 2, dt), 10)
    sol = solve_ivp(rhs, (0, t_end), s0, t_eval=t, rtol=1e-8, atol=1e-10, max_step=0.02)
    if not sol.success:
        raise RuntimeError(sol.message)

    # recompute inputs along the solution for plotting and metrics
    eta, nu, z = sol.y[:6], sol.y[6:12], sol.y[12:]
    cmd = np.array([ctrl.command(ti, eta[:, k], nu[:, k], z[:, k], ref) for k, ti in enumerate(t)]).T
    tau_u, tau_r, tp, ts = thrusters(cmd[0], cmd[1], limits)
    refs = np.array([ref(ti) for ti in t]).T
    return dict(t=t, u=nu[0], v=nu[1], r=nu[5], x=eta[0], y=eta[1],
                z=eta[2], phi=eta[3], theta=eta[4],
                tau_u=tau_u, tau_r=tau_r, Tp=tp, Ts=ts, ud=refs[0], rd=refs[2],
                eu=nu[0] - refs[0], er=nu[5] - refs[2], limits=limits)


def settling_time(t, e):
    """First time after which |e| stays within 2 % of |e(0)| (NaN if never)."""
    out = np.where(np.abs(e) > 0.02 * abs(e[0]))[0]
    if len(out) == 0:
        return 0.0
    return np.nan if out[-1] == len(t) - 1 else t[out[-1] + 1]


def overshoot(e):
    """How far the response goes past the target, in % of the initial error."""
    if abs(e[0]) < 1e-9:
        return 0.0
    return 100 * max(0.0, np.max(-np.sign(e[0]) * e)) / abs(e[0])


def metrics(res):
    t, eu, er = res["t"], res["eu"], res["er"]
    lim = res["limits"]
    at_limit = (np.maximum(res["Tp"], res["Ts"]) >= lim[1] - 1e-6) | \
               (np.minimum(res["Tp"], res["Ts"]) <= -lim[0] + 1e-6)
    return {
        "Surge RMS error (m/s)": np.sqrt(np.mean(eu**2)),
        "Yaw RMS error (rad/s)": np.sqrt(np.mean(er**2)),
        "Surge settling time (s)": settling_time(t, eu),
        "Yaw settling time (s)": settling_time(t, er),
        "Surge overshoot (%)": overshoot(eu),
        "Yaw overshoot (%)": overshoot(er),
        "Final surge error (m/s)": eu[-1],
        "Final yaw error (rad/s)": er[-1],
        "Peak surge force (N)": np.max(np.abs(res["tau_u"])),
        "Peak yaw moment (N m)": np.max(np.abs(res["tau_r"])),
        "Control effort (N^2 s)": np.trapezoid(res["tau_u"]**2, t),
        "Time at thrust limit (s)": np.trapezoid(at_limit.astype(float), t),
    }
