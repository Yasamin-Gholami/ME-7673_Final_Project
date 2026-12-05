"""Controllers: sliding mode control (proposed) and filtered PID (baseline).

Both control surge speed u and yaw rate r. Heave, roll and pitch are not
controlled; the restoring forces keep them small. The reference function
ref(t) returns (u_d, u_d_dot, r_d, r_d_dot).
"""
import numpy as np
from model import NOMINAL, coriolis, drag, restoring, make_boat, M_NOM


def known_terms(b, eta, nu):
    """Coriolis + drag + restoring force in the surge row (0) and yaw row (5)
    of M nu_dot = tau - C nu - D nu - g, computed with boat b."""
    f = coriolis(b, nu) + drag(b, nu) + restoring(b, eta)
    return f[0], f[5]


# --------------------------------------------------------------- SMC
class SMC:
    """Sliding mode controller with a boundary layer.

    Sliding variables: s_u = u - u_d,  s_r = r - r_d
    tau_u = M11 (u_d_dot - k_u s_u - K_u sat(s_u/phi_u)) + [C nu + D nu + g]_surge
    tau_r = M66 (r_d_dot - k_r s_r - K_r sat(s_r/phi_r)) + [C nu + D nu + g]_yaw
    The bracket terms use the NOMINAL boat and the measured 6-DOF state.
    K must be larger than what the model error and disturbances can push
    (see design_smc_gains).
    """
    name = "SMC"
    n_states = 0

    def __init__(self, K, k=(1.0, 2.0), phi=(0.05, 0.05), boat=NOMINAL):
        self.K, self.k, self.phi, self.b = K, k, phi, boat

    def start(self, nu0, ref):
        return []

    def command(self, t, eta, nu, z, ref):
        ud, ud_dot, rd, rd_dot = ref(t)
        su, sr = nu[0] - ud, nu[5] - rd
        fu, fr = known_terms(self.b, eta, nu)
        tau_u = self.b.M[0] * (ud_dot - self.k[0] * su - self.K[0] * np.clip(su / self.phi[0], -1, 1)) + fu
        tau_r = self.b.M[5] * (rd_dot - self.k[1] * sr - self.K[1] * np.clip(sr / self.phi[1], -1, 1)) + fr
        return tau_u, tau_r

    def update(self, t, eta, nu, z, ref, tau_cmd, tau_real):
        return []


def design_smc_gains(mass_range=(0.8, 1.2), drag_range=(0.8, 1.2), load=(2.0, 0.5), margin=0.1):
    """Smallest K that satisfies the stability condition  M_hat * K >= |Delta|_max.

    Delta = (known terms of the real boat) - (known terms of the nominal boat)
            + environmental load.
    Each term of Delta is bounded on its own (triangle inequality) over the
    design range: mass and drag 0.8-1.2 x nominal, and the speeds and angles
    the boat reaches: 0 <= u <= 2.5 m/s, |v| <= 0.3 m/s, |r| <= 0.6 rad/s,
    |w| <= 0.05 m/s, |p|, |q| <= 0.3 rad/s, |z| <= 0.02 m, |phi|, |theta| <= 0.1 rad."""
    b0 = NOMINAL
    U, V, Wh, P, Q, R = 2.5, 0.3, 0.05, 0.3, 0.3, 0.6
    Z, PHI, TH = 0.02, 0.1, 0.1
    worst_u = worst_r = 0.0
    for mr in np.linspace(*mass_range, 5):
        for ds in np.linspace(*drag_range, 5):
            b = make_boat(mr * M_NOM, ds)
            dM = np.abs(b.M - b0.M)
            # surge row: C = q M3 w - r M2 v,  D = (Xu + Xuu|u|) u,  g = -Kz z sin(theta)
            cu = dM[2] * Q * Wh + dM[1] * R * V
            du = abs((b.D_lin[0] - b0.D_lin[0]) * U + (b.D_quad[0] - b0.D_quad[0]) * U**2)
            gu = abs(b.Kz - b0.Kz) * Z * np.sin(TH)
            # yaw row: C = (M5 - M4) p q + (M2 - M1) u v,  D = (Nr + Nrr|r|) r,  g = 0
            cr = abs((b.M[4] - b.M[3]) - (b0.M[4] - b0.M[3])) * P * Q \
                + abs((b.M[1] - b.M[0]) - (b0.M[1] - b0.M[0])) * U * V
            dr = abs((b.D_lin[5] - b0.D_lin[5]) * R + (b.D_quad[5] - b0.D_quad[5]) * R**2)
            worst_u = max(worst_u, cu + du + gu)
            worst_r = max(worst_r, cr + dr)
    Du, Dr = worst_u + load[0], worst_r + load[1]
    return (Du / b0.M[0] + margin, Dr / b0.M[5] + margin), (Du, Dr)


# --------------------------------------------------------------- PID
def pid_gains(wn=(1.0, 3.0), Kd=(1.0, 0.5), u_op=1.5, r_op=0.3, boat=NOMINAL):
    """Pole placement on each channel linearized at (u_op, r_op):
    (M + Kd) s^2 + (D + Kp) s + Ki = 0  matched to  s^2 + 2 wn s + wn^2."""
    Du = boat.D_lin[0] + 2 * boat.D_quad[0] * u_op
    Dr = boat.D_lin[5] + 2 * boat.D_quad[5] * r_op
    out = []
    for M, D, w, kd in [(boat.M[0], Du, wn[0], Kd[0]), (boat.M[5], Dr, wn[1], Kd[1])]:
        out.append((2 * w * (M + kd) - D, w**2 * (M + kd), kd))
    return out


class PID:
    """Independent PID on surge and yaw-rate errors, filtered derivative
    (time constant Tf) and back-calculation anti-windup (time constant Tt)."""
    name = "PID"
    n_states = 4                                  # [int e_u, int e_r, q_u, q_r]

    def __init__(self, gains=None, Tf=0.05, Tt=0.5):
        (self.Kpu, self.Kiu, self.Kdu), (self.Kpr, self.Kir, self.Kdr) = gains or pid_gains()
        self.Tf, self.Tt = Tf, Tt

    def start(self, nu0, ref):
        ud, _, rd, _ = ref(0.0)
        return [0.0, 0.0, nu0[0] - ud, nu0[5] - rd]    # filter starts at e(0): no kick

    def _err(self, t, nu, ref):
        ud, _, rd, _ = ref(t)
        return nu[0] - ud, nu[5] - rd

    def command(self, t, eta, nu, z, ref):
        eu, er = self._err(t, nu, ref)
        tau_u = -self.Kpu * eu - self.Kiu * z[0] - self.Kdu * (eu - z[2]) / self.Tf
        tau_r = -self.Kpr * er - self.Kir * z[1] - self.Kdr * (er - z[3]) / self.Tf
        return tau_u, tau_r

    def update(self, t, eta, nu, z, ref, tau_cmd, tau_real):
        eu, er = self._err(t, nu, ref)
        return [eu - (tau_real[0] - tau_cmd[0]) / (self.Kiu * self.Tt),
                er - (tau_real[1] - tau_cmd[1]) / (self.Kir * self.Tt),
                (eu - z[2]) / self.Tf, (er - z[3]) / self.Tf]
