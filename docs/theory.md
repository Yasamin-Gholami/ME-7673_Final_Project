# Theory and derivations

This file has the full math behind the README. Symbols are defined in the README (Section 2).

## 1. 6-DOF model

Fossen's model for a marine vessel [3], with the body frame at the centre of gravity and left–right symmetry:

```math
M\dot\nu + C(\nu)\nu + D(\nu)\nu + g(\eta) = \tau + w_{env},\qquad \dot\eta=J(\eta)\nu
```

with $`\nu=[\nu_1;\nu_2]`$, $`\nu_1=[u,v,w]^T`$ (linear velocities) and $`\nu_2=[p,q,r]^T`$ (angular velocities).

**Inertia.** Rigid body plus added mass, both diagonal:

```math
M=\mathrm{diag}(m,m,m,I_x,I_y,I_z)+\mathrm{diag}(A_{11},\dots,A_{66})
=\mathrm{diag}(18.46,\ 38.10,\ 51.46,\ 5.95,\ 5.64,\ 4.58)
```

**Coriolis.** For a diagonal $`M`$ with $`M_1=\mathrm{diag}(M_{11},M_{22},M_{33})`$ and $`M_2=\mathrm{diag}(M_{44},M_{55},M_{66})`$, Kirchhoff's equations give [3]:

```math
C(\nu)\nu=\begin{bmatrix}\nu_2\times M_1\nu_1\\ \nu_2\times M_2\nu_2+\nu_1\times M_1\nu_1\end{bmatrix}
```

- Surge row: $`M_{33}qw-M_{22}rv`$.
- Yaw row: $`(M_{55}-M_{44})pq+(M_{22}-M_{11})uv`$. The second term is the Munk moment.

**Drag.**
- Surge, sway and yaw: linear plus quadratic, measured on a BlueBoat [9], e.g. $`(X_u+X_{|u|u}|u|)u`$.
- Heave, roll and pitch: linear, from an assumed damping ratio $`\zeta=0.3`$: $`d_i=2\zeta\sqrt{k_iM_{ii}}`$, where $`k_i`$ is the restoring stiffness below.

**Restoring forces.** Weight $`W=mg`$ acts at the centre of gravity. Buoyancy $`B=W+K_zz`$ grows when the boat is pushed down ($`z>0`$), with heave stiffness $`K_z=\rho gA_{wp}`$. Using metacentric heights for roll and pitch [3]:

```math
g(\eta)=\begin{bmatrix}(W-B)\sin\theta\\ -(W-B)\cos\theta\sin\phi\\ -(W-B)\cos\theta\cos\phi\\ W\overline{GM}_T\cos\theta\sin\phi\\ W\overline{GM}_L\sin\theta\\ 0\end{bmatrix},\qquad W-B=-K_zz
```

**Hydrostatics** (two hulls; each with length $`L_h=1.10`$ m, beam $`b_h=0.20`$ m, block coefficient $`C_B=0.5`$ and waterplane coefficient $`C_{WP}=0.7`$, all **assumed**):
- Draft: $`m/\rho=2L_hb_hC_BT`$, so $`T=0.077`$ m.
- Waterplane area: $`A_{wp}=2C_{WP}L_hb_h=0.308`$ m², so $`K_z=3020`$ N/m.
- Metacentric heights: $`\overline{GM}=\overline{BM}+\overline{KB}-\overline{KG}`$, with $`\overline{BM}=I_{wp}/\nabla`$ and $`\overline{KB}=T/2`$. The centre of gravity is $`\overline{KG}=0.15`$ m above the keel (**assumed**).
  - Roll: $`I_{wp,T}=2C_{WP}(L_hb_h^3/12+L_hb_h\,y_h^2)`$, where $`y_h=0.365`$ m is the hull offset, giving $`\overline{GM}_T=2.38`$ m. The hull spacing makes a catamaran very stiff in roll.
  - Pitch: $`I_{wp,L}=2C_{WP}b_hL_h^3/12`$, giving $`\overline{GM}_L=1.73`$ m.

**Thrusters.** Port and starboard thrust $`T_p,T_s`$, a distance $`B=0.73`$ m apart and $`z_t=0.15`$ m below the centre of gravity:

```math
\tau=[\,T_p+T_s,\ 0,\ 0,\ 0,\ z_t(T_p+T_s),\ \tfrac B2(T_p-T_s)\,]^T,\qquad -40.2\le T_{p,s}\le51.5\ \text{N}
```

**Kinematics.** $`\dot\eta_1=R(\phi,\theta,\psi)\nu_1`$ (rotation matrix) and $`\dot\eta_2=T(\phi,\theta)\nu_2`$ (Euler-angle rates) [3].

## 2. Added mass (estimates)

- Surge (Söding [7]), per hull: $`A_{11}=2.7\rho\nabla_h^{5/3}/L_h^2`$. Total 1.56 kg.
- Sway (Clarke [6]), per hull: $`A_{22}=\tfrac12\rho\pi T^2L_h[1+0.16C_Bb_h/T-5.1(b_h/L_h)^2]`$. Total 21.2 kg.
- Heave (strip theory, half-circle section [3]), per hull: $`A_{33}=\rho\pi b_h^2L_h/8`$. Total 34.6 kg.
- Roll: heave added mass at the hull offset, $`A_{44}=A_{33}y_h^2`$. Total 4.60 kg·m².
- Pitch: heave added mass spread along the hull, $`A_{55}=A_{33}L_h^2/12`$. Total 3.48 kg·m².
- Yaw (Clarke [6]), per hull: $`\tfrac12\rho\pi T^2L_h^3[\tfrac1{12}+0.017C_Bb_h/T-0.33b_h/L_h]`$, plus $`A_{11,h}y_h^2`$ for the hull offset. Total 1.33 kg·m².

## 3. Open-loop stability (constant thrust $`\tau_u=10`$ N, $`\tau_r=3`$ N·m)

**Equilibrium.** The positions $`x,y`$ and the heading $`\psi`$ only drift, so the equilibrium is defined by $`\dot\nu=0`$ and $`\dot z=\dot\phi=\dot\theta=0`$: 9 equations in $`x_r=[u,v,w,p,q,r,z,\phi,\theta]`$.
- Solving numerically from 200 random guesses gives **one** solution: $`u=1.068`$, $`v=-0.114`$, $`w=0.006`$, $`p=-0.002`$, $`q\approx0`$, $`r=0.392`$, $`z=-0.0005`$, $`\phi=0.0002`$, $`\theta=0.006`$.
- The small $`w`$ and $`p`$ are needed so that $`\dot z=\dot\phi=0`$ while the boat is trimmed bow-up.
- At this point the restoring pitch moment, 1.73 N·m, balances the thruster's pitch moment.

**Linearization.** $`A=\partial\dot x_r/\partial x_r`$ at the equilibrium (finite differences) has eigenvalues

```math
-1.10\pm0.41j,\quad -5.34,\quad -2.09\pm8.16j,\quad -2.43\pm7.75j,\quad -2.36\pm5.57j
```

All real parts are negative, so the equilibrium is **locally exponentially stable** (Lyapunov's indirect method).

**Lyapunov function.** Solve $`A^TP+PA=-I`$. $`P`$ has eigenvalues between 0.078 and 13.2, so $`P>0`$, and $`V=e^TPe`$ with $`e=x_r-x_{r,e}`$ satisfies $`\dot V=-\|e\|^2+O(\|e\|^3)`$ near the equilibrium [10, Thm 4.7]. This proves local exponential stability.

**Why only local:** $`g(\eta)`$ contains $`\sin\phi`$ and $`\sin\theta`$, which stop growing at large angles, so a global quadratic bound does not hold. All simulated starts, including roll 0.2 rad and heave 3 cm, converge.

## 4. Sliding mode controller

**Sliding variables.** The controlled outputs are velocities, so each channel is first order and the sliding variable is the error itself: $`s_u=u-u_d`$, $`s_r=r-r_d`$.

**Dynamics of $`s`$.** The surge row of the model:

```math
M_{11}\dot s_u = \tau_u - f_u(\eta,\nu) + w_u - M_{11}\dot u_d,\qquad f_u=[C\nu+D\nu+g]_{\text{surge}}
```

**Control law** = equivalent control (cancel what we know) + reaching law (Gao & Hung [12]), with $`\mathrm{sat}`$ in place of $`\mathrm{sign}`$ (boundary layer, Slotine & Li [11]):

```math
\begin{aligned}
\tau_u &= \hat M_{11}\big(\dot u_d - k_us_u - K_u\,\mathrm{sat}(s_u/\phi_b)\big) + \hat f_u(\eta,\nu)\\
\tau_r &= \hat M_{66}\big(\dot r_d - k_rs_r - K_r\,\mathrm{sat}(s_r/\phi_b)\big) + \hat f_r(\eta,\nu)
\end{aligned}
```

Hats mean nominal values (what the controller believes); $`\eta`$ and $`\nu`$ are measured.

**Closed loop.** With $`\hat M_{11}\approx M_{11}`$ in the feedback term:

```math
M_{11}\dot s_u = -M_{11}k_us_u - M_{11}K_u\,\mathrm{sat}(s_u/\phi_b) + \Delta_u,\qquad
\Delta_u=\hat f_u-f_u+w_u
```

**Lyapunov proof.** Take $`V=\tfrac12M_{11}s_u^2`$.

- **Outside the boundary layer** ($`|s_u|>\phi_b`$, so $`\mathrm{sat}=\mathrm{sign}`$):

```math
\dot V = -M_{11}k_us_u^2 - M_{11}K_u|s_u| + s_u\Delta_u \le -M_{11}k_us_u^2-(M_{11}K_u-|\Delta_u|)|s_u|
```

- **Condition:** if $`M_{11}K_u\ge|\Delta_u|_{\max}+\eta_0`$ with $`\eta_0>0`$, then $`\dot V\le-\eta_0|s_u|<0`$. The error reaches the layer in finite time and cannot leave it.
- **Inside the layer** the law is linear: $`\dot s_u=-(k_u+K_u/\phi_b)s_u+\Delta_u/M_{11}`$, so

```math
|s_u|\le\frac{|\Delta_u|_{\max}}{M_{11}(k_u+K_u/\phi_b)}\ \ (\le\phi_b)
```

- **Nominal boat, no disturbance** ($`\Delta_u=0`$): $`s_u\to0`$ exactly.

The yaw channel is the same, with $`V=\tfrac12M_{66}s_r^2`$.

**The guarantee.** It holds whenever the real boat, the states and the loads stay inside the design range below and the thrusters are not saturated.

**Gain choice from the condition.** Each term of $`\Delta`$ is bounded on its own (triangle inequality) over:
- mass 0.8–1.2 × nominal;
- drag 0.8–1.2 × nominal;
- states $`0\le u\le2.5`$ m/s, $`|v|\le0.3`$ m/s, $`|r|\le0.6`$ rad/s, $`|w|\le0.05`$ m/s, $`|p|,|q|\le0.3`$ rad/s, $`|z|\le0.02`$ m, $`|\phi|,|\theta|\le0.1`$ rad;
- loads 2 N (surge) and 0.5 N·m (yaw).

The result is $`|\Delta_u|_{\max}=12.9`$ N and $`|\Delta_r|_{\max}=8.4`$ N·m. So

```math
K_u=\frac{12.9}{18.46}+0.1=0.80\ \mathrm{m/s^2},\qquad K_r=\frac{8.4}{4.58}+0.1=1.95\ \mathrm{rad/s^2}
```

The other gains: $`k_u=1`$ s⁻¹ and $`k_r=2`$ s⁻¹ set the speed of the linear part, and $`\phi_b=0.05`$ is the layer width (smaller = more accurate but more aggressive).

**Uncontrolled motions stay bounded.**
- Sway: $`M_{22}\dot v=-M_{11}ur-(Y_v+Y_{|v|v}|v|)v+\dots`$. The drag always opposes $`v`$, and the forcing $`ur`$ is bounded.
- Heave, roll and pitch: these are damped mass-spring systems (stiffness $`K_z`$, $`W\overline{GM}_T`$, $`W\overline{GM}_L`$) driven by small bounded forcing (Coriolis terms and the thruster pitch moment), so they stay near their equilibrium (Section 3).

## 5. PID baseline

Each channel is linearized at the target: $`G_i(s)=1/(M_is+D_i)`$, with $`D_u=X_u+2X_{|u|u}u_d=20.95`$ and $`D_r=N_r+2N_{|r|r}r_d=17.64`$.

With PID $`K_p+K_i/s+K_ds`$, the closed-loop polynomial is $`(M+K_d)s^2+(D+K_p)s+K_i`$. Matching it to $`s^2+2\omega_ns+\omega_n^2`$ (critical damping) gives

```math
K_p=2\omega_n(M+K_d)-D,\qquad K_i=\omega_n^2(M+K_d)
```

$`\omega_{n,u}=1`$ rad/s and $`\omega_{n,r}=3`$ rad/s were picked as the fastest values that keep the thrust within the limits in the three test cases. The derivative is filtered ($`T_f=0.05`$ s), and back-calculation anti-windup ($`T_t=0.5`$ s) [8] stops the integrator from growing while a thruster is saturated.
