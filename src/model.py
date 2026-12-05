"""BlueBoat 6-DOF model and thrusters (Fossen [3]).

State: eta = [x, y, z, phi, theta, psi]  position (NED, z down) and Euler angles
       nu  = [u, v, w, p, q, r]          surge, sway, heave, roll, pitch, yaw rates
Equation of motion:  M nu_dot + C(nu) nu + D(nu) nu + g(eta) = tau + w_env
                     eta_dot = J(eta) nu

Sources (full list in README):
  [1] BlueBoat datasheet   [2] BlueBoat operator's guide   [3] Fossen (2021)
  [5] Blue Robotics M200/T200 pages   [6] Clarke et al. (1983)   [7] Soding (1982)
  [9] Sheltraw et al., arXiv:2610.12202 (measured BlueBoat drag)
"""
from dataclasses import dataclass
import numpy as np

RHO, G = 1000.0, 9.80665            # fresh water (kg/m^3), gravity (m/s^2)

# ---------------- manufacturer data
M_NOM = 14.5 + 2.4                  # kg: boat [1] + two batteries [2]
L, W_BOAT = 1.20, 0.93              # m: length, width [1]

# ---------------- measured BlueBoat drag [9] (surge, sway, yaw)
XU, XUU = 0.46, 6.83
YV, YVV = 54.89, 114.30
NR, NRR = 6.38, 18.76

# ---------------- ASSUMED geometry (not published; measure from CAD to improve)
L_HULL, B_HULL = 1.10, 0.20         # m: waterline length and beam of one hull
C_B, C_WP = 0.50, 0.70              # block and waterplane coefficients of one hull
H_MASS = 0.30                       # m: height of the mass distribution (for I_x, I_y)
KG = 0.15                           # m: centre of gravity above the keel
Z_THR = 0.15                        # m: thrusters below the centre of gravity
B_THR = W_BOAT - B_HULL             # m: distance between thrusters = hull spacing
Y_HULL = B_THR / 2                  # m: hull offset from the centreline
ZETA = 0.3                          # assumed damping ratio in heave, roll and pitch

# ---------------- thruster limits per thruster (N)
T_FWD, T_REV = 5.25 * G, 4.1 * G    # 51.5 / 40.2 N at 16 V [5]
T_FWD_LOW, T_REV_LOW = 20.0, 10.0   # tighter limits used on a BlueBoat in [9]


@dataclass(frozen=True)
class Boat:
    M: np.ndarray        # 6 diagonal inertias (rigid body + added mass)
    D_lin: np.ndarray    # 6 linear drag coefficients
    D_quad: np.ndarray   # 6 quadratic drag coefficients
    Kz: float            # heave stiffness rho*g*A_wp            (N/m)
    W: float             # weight m*g                             (N)
    GMT: float           # transverse metacentric height (roll)   (m)
    GML: float           # longitudinal metacentric height (pitch)(m)

    # names used by the controllers
    @property
    def m11(self): return self.M[0]
    @property
    def m66(self): return self.M[5]


def hydrostatics(m):
    """Draft, waterplane area and metacentric heights of the two hulls."""
    vol = m / RHO                                        # displaced volume
    T = vol / (2 * L_HULL * B_HULL * C_B)                # draft
    A_wp = 2 * C_WP * L_HULL * B_HULL                    # waterplane area
    I_T = 2 * C_WP * (L_HULL * B_HULL**3 / 12 + L_HULL * B_HULL * Y_HULL**2)
    I_L = 2 * C_WP * B_HULL * L_HULL**3 / 12
    KB = T / 2
    GMT = I_T / vol + KB - KG                            # GM = BM + KB - KG
    GML = I_L / vol + KB - KG
    return T, A_wp, GMT, GML


def added_mass(m):
    """Diagonal added mass of the two hulls (positive numbers).
    surge: Soding [7]; sway, yaw: Clarke [6]; heave: half-circle section
    rho*pi*b^2/8 per metre (strip theory, [3]); roll, pitch: heave added mass
    moved to the hull offset / spread along the length."""
    T, _, _, _ = hydrostatics(m)
    vol_h = m / RHO / 2
    a11 = 2.7 * RHO * vol_h**(5 / 3) / L_HULL**2
    a22 = 0.5 * RHO * np.pi * T**2 * L_HULL * (1 + 0.16 * C_B * B_HULL / T - 5.1 * (B_HULL / L_HULL)**2)
    a33 = RHO * np.pi * B_HULL**2 / 8 * L_HULL
    a66 = 0.5 * RHO * np.pi * T**2 * L_HULL**3 * (1 / 12 + 0.017 * C_B * B_HULL / T - 0.33 * B_HULL / L_HULL)
    a44 = a33 * Y_HULL**2
    a55 = a33 * L_HULL**2 / 12
    return 2 * np.array([a11, a22, a33, a44, a55, a66 + a11 * Y_HULL**2])


def make_boat(m=M_NOM, drag_scale=1.0):
    """Boat of mass m. Inertia, added mass and hydrostatics follow the mass;
    drag_scale multiplies all drag coefficients."""
    Ix = m * (W_BOAT**2 + H_MASS**2) / 12                # box estimates
    Iy = m * (L**2 + H_MASS**2) / 12
    Iz = m * (L**2 + W_BOAT**2) / 12
    M = np.array([m, m, m, Ix, Iy, Iz]) + added_mass(m)
    _, A_wp, GMT, GML = hydrostatics(m)
    Kz, W = RHO * G * A_wp, m * G
    # heave, roll, pitch damping from the assumed damping ratio: d = 2 zeta sqrt(k M)
    d3 = 2 * ZETA * np.sqrt(Kz * M[2])
    d4 = 2 * ZETA * np.sqrt(W * GMT * M[3])
    d5 = 2 * ZETA * np.sqrt(W * GML * M[4])
    s = drag_scale
    D_lin = s * np.array([XU, YV, d3, d4, d5, NR])
    D_quad = s * np.array([XUU, YVV, 0.0, 0.0, 0.0, NRR])
    return Boat(M, D_lin, D_quad, Kz, W, GMT, GML)


NOMINAL = make_boat()


def coriolis(b, nu):
    """C(nu) nu for a diagonal M with the origin at the centre of gravity:
    [nu2 x (M1 nu1),  nu2 x (M2 nu2) + nu1 x (M1 nu1)]  (Fossen [3])."""
    n1, n2 = nu[:3], nu[3:]
    p1, p2 = b.M[:3] * n1, b.M[3:] * n2
    return np.concatenate([np.cross(n2, p1), np.cross(n2, p2) + np.cross(n1, p1)])


def drag(b, nu):
    return (b.D_lin + b.D_quad * np.abs(nu)) * nu


def restoring(b, eta):
    """Restoring forces g(eta) from gravity and buoyancy (Fossen [3]).
    Buoyancy minus weight changes with heave: B - W = Kz * z.
    Roll and pitch are pushed back upright through the metacentric heights."""
    z, phi, theta = eta[2], eta[3], eta[4]
    BW = b.Kz * z                                        # extra buoyancy when pushed down
    return np.array([-BW * np.sin(theta),
                     BW * np.cos(theta) * np.sin(phi),
                     BW * np.cos(theta) * np.cos(phi),
                     b.W * b.GMT * np.cos(theta) * np.sin(phi),
                     b.W * b.GML * np.sin(theta),
                     0.0])


def kinematics(eta, nu):
    """eta_dot = J(eta) nu: rotate body velocities to the earth frame (Euler angles)."""
    phi, th, psi = eta[3:]
    cphi, sphi, cth, sth, cpsi, spsi = np.cos(phi), np.sin(phi), np.cos(th), np.sin(th), np.cos(psi), np.sin(psi)
    R = np.array([[cpsi * cth, -spsi * cphi + cpsi * sth * sphi, spsi * sphi + cpsi * cphi * sth],
                  [spsi * cth, cpsi * cphi + sphi * sth * spsi, -cpsi * sphi + sth * spsi * cphi],
                  [-sth, cth * sphi, cth * cphi]])
    T = np.array([[1, sphi * np.tan(th), cphi * np.tan(th)],
                  [0, cphi, -sphi],
                  [0, sphi / cth, cphi / cth]])
    return np.concatenate([R @ nu[:3], T @ nu[3:]])


def thrust_to_tau(tau_u, tau_r):
    """6-DOF force vector from surge force and yaw moment. The thrusters sit
    Z_THR below the centre of gravity, so forward thrust also pitches the bow up."""
    return np.array([tau_u, 0.0, 0.0, 0.0, Z_THR * tau_u, tau_r])


def dynamics(b, eta, nu, tau_u, tau_r, w_env=np.zeros(6)):
    """Returns (eta_dot, nu_dot)."""
    rhs = thrust_to_tau(tau_u, tau_r) + w_env - coriolis(b, nu) - drag(b, nu) - restoring(b, eta)
    return kinematics(eta, nu), rhs / b.M


def thrusters(tau_u, tau_r, limits=(T_REV, T_FWD)):
    """Split (tau_u, tau_r) into port/starboard thrust, clip each to its
    limits, and return the force and moment the boat actually gets."""
    tp = np.clip(tau_u / 2 + tau_r / B_THR, -limits[0], limits[1])
    ts = np.clip(tau_u / 2 - tau_r / B_THR, -limits[0], limits[1])
    return tp + ts, B_THR / 2 * (tp - ts), tp, ts
