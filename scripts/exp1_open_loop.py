"""Experiment 1: open loop (no controller), constant thrust tau_u = 10 N,
tau_r = 3 N m, full 6-DOF model. Finds the equilibrium, checks its stability
with the Jacobian and a Lyapunov equation, and simulates 3 starting conditions."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve
from scipy.linalg import solve_continuous_lyapunov
import matplotlib.pyplot as plt
from model import NOMINAL as b, dynamics, restoring
from plotting import save, write_csv, TAB, REF

TAU_U, TAU_R = 10.0, 3.0
# starting conditions: [u, v, w, p, q, r] and initial heave z (m), roll phi, pitch theta (rad)
CASES = [dict(nu=[0, 0, 0, 0, 0, 0], zpt=[0, 0, 0]),
         dict(nu=[2, 0.5, 0, 0, 0, 0.5], zpt=[0.03, 0.2, 0.05]),
         dict(nu=[-2, -1, 0, 0, 0, -0.5], zpt=[-0.03, -0.2, -0.05])]


def reduced(x):
    """Equilibrium equations: the 6 accelerations and the rates of z, phi, theta
    must be zero. x = [u, v, w, p, q, r, z, phi, theta]; x, y, psi just drift."""
    eta = np.array([0, 0, x[6], x[7], x[8], 0.0])
    eta_dot, nu_dot = dynamics(b, eta, x[:6], TAU_U, TAU_R)
    return np.concatenate([nu_dot, eta_dot[2:5]])


# 1) equilibrium from many random guesses
found = []
for guess in np.random.default_rng(0).uniform(-1, 1, (200, 9)) * [3, 1, 0.1, 0.5, 0.5, 1, 0.05, 0.3, 0.3]:
    x, _, ok, _ = fsolve(reduced, guess, full_output=True)
    if ok == 1 and np.max(np.abs(reduced(x))) < 1e-9 and not any(np.allclose(x, y, atol=1e-6) for y in found):
        found.append(x)
xe = found[0]

# 2) Jacobian (finite differences) and its eigenvalues
A = np.zeros((9, 9))
for j in range(9):
    h = np.zeros(9)
    h[j] = 1e-6
    A[:, j] = (reduced(xe + h) - reduced(xe - h)) / 2e-6
eig = np.linalg.eigvals(A)

# 3) Lyapunov equation A^T P + P A = -I. If P > 0, V = e^T P e proves local
#    exponential stability of the equilibrium.
P = solve_continuous_lyapunov(A.T, -np.eye(9))
eigP = np.linalg.eigvalsh(P)

g_e = restoring(b, np.array([0, 0, xe[6], xe[7], xe[8], 0]))
names = ["u", "v", "w", "p", "q", "r", "z", "phi", "theta"]
with open(TAB / "exp1_open_loop.txt", "w") as fh:
    for k, v in [("number of equilibria found", len(found)),
                 ("equilibrium " + str(names), np.round(xe, 6)),
                 ("restoring force g at equilibrium", np.round(g_e, 4)),
                 ("Jacobian eigenvalues", np.round(eig, 4)),
                 ("max real part", eig.real.max()),
                 ("eig(P) min / max", (eigP.min(), eigP.max()))]:
        print(k, "=", v)
        print(k, "=", v, file=fh)

# 4) simulate 3 starting conditions for 30 s
t = np.linspace(0, 30, 3001)
fig, ax = plt.subplots(3, 2, figsize=(15, 10), sharex=True)
rows = []
for i, c in enumerate(CASES):
    s0 = [0, 0, c["zpt"][0], c["zpt"][1], c["zpt"][2], 0, *c["nu"]]
    sol = solve_ivp(lambda tt, s: np.concatenate(dynamics(b, s[:6], s[6:], TAU_U, TAU_R)),
                    (0, 30), s0, t_eval=t, rtol=1e-9, atol=1e-11, max_step=0.02)
    eta, nu = sol.y[:6], sol.y[6:]
    for a, y in zip(ax.T.flat, [nu[0], nu[1], nu[5], eta[2], eta[3], eta[4]]):
        a.plot(t, y, ls=["-", "--", "-."][i], label=f"Case {i+1}")
    rows.append([i + 1, *np.round(nu[:, -1], 5), *np.round(eta[2:5, -1], 5)])
eq = [xe[0], xe[1], xe[5], xe[6], xe[7], xe[8]]
labels = ["Surge $u$ (m/s)", "Sway $v$ (m/s)", "Yaw rate $r$ (rad/s)",
          "Heave $z$ (m, down +)", r"Roll $\phi$ (rad)", r"Pitch $\theta$ (rad)"]
for a, y, lab in zip(ax.T.flat, eq, labels):
    a.axhline(y, **REF, label="Equilibrium")
    a.set_ylabel(lab)
    a.legend(loc="right", fontsize=11)
ax[-1, 0].set_xlabel("Time (s)")
ax[-1, 1].set_xlabel("Time (s)")
fig.suptitle("Open loop, 6-DOF, constant thrust (10 N, 3 N·m)")
save(fig, "1_open_loop.png")
write_csv("exp1_open_loop.csv", ["Case", "u", "v", "w", "p", "q", "r", "z", "phi", "theta"], rows)
