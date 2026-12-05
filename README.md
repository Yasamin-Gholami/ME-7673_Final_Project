# Sliding Mode Control of the BlueBoat

**Author:** Yasamin Gholami · **Course:** ME 7673 – Advanced Control · **Instructor:** Dr. Corina Barbalata · **Fall 2026**

## 1. Project description

The BlueBoat is a small autonomous surface vessel (ASV) from Blue Robotics with two hulls and one thruster on each hull. It steers by running the thrusters at different speeds. The boat moves in **six ways**: surge (forward), sway (sideways), heave (up/down), roll, pitch and yaw (turning). It has **only two controls**: a forward force and a turning moment. It is *underactuated*.

**Goal:** make the boat follow a desired forward speed $`u_d`$ and turning rate $`r_d`$, even when the model is wrong or wind and waves push it. Heave, roll and pitch are not controlled; buoyancy (the restoring forces) keeps them small.

**Connection to the midterm proposal.** The midterm proposal, *Nonlinear Control with Stability and Safety Guarantees for Underactuated Surface Vessels in Uncertain Coastal Waters*, combined a Gaussian-process (GP) trajectory planner, a backstepping / integral line-of-sight (ILOS) path-following controller and control barrier functions (CBFs) for obstacle avoidance on the BlueBoat. This project implements one part of it: the **inner velocity-tracking loop** of Objective O1. In the proposal, the guidance loop computes a desired surge speed and yaw rate, and the controller must drive the velocity errors to zero despite a bounded disturbance $`\|\tau_w\|\le\bar w`$. This project solves that problem using the Fossen model of the proposal (added mass, linear-plus-quadratic drag, two thrusters), extended to all six degrees of freedom with restoring forces. The drag coefficients come from published BlueBoat identification [9], which replaces the Year 1 identification step of the proposal. A **sliding mode controller (SMC)** is designed for this loop and compared with a **PID** controller.

## 2. Symbols

| Symbol | Meaning | Unit |
|---|---|---|
| $`\nu=[u,v,w,p,q,r]^T`$ | surge, sway, heave speed; roll, pitch, yaw rate (body frame) | m/s, rad/s |
| $`\eta=[x,y,z,\phi,\theta,\psi]^T`$ | north, east, down position; roll, pitch, yaw angle | m, rad |
| $`u_d, r_d`$ | desired surge speed and yaw rate | m/s, rad/s |
| $`e_u=u-u_d`$, $`e_r=r-r_d`$ | tracking errors | m/s, rad/s |
| $`\tau_u, \tau_r`$ | surge force, yaw moment from the thrusters | N, N·m |
| $`T_p, T_s`$ | port (left) and starboard (right) thruster force | N |
| $`M=\mathrm{diag}(M_{11},\dots,M_{66})`$ | inertia (boat + water it drags along) | kg, kg·m² |
| $`C(\nu)`$, $`D(\nu)`$, $`g(\eta)`$ | Coriolis, drag, restoring forces | – |
| $`s`$ | sliding variable (here equal to the error) | – |
| $`k, K, \phi_b`$ | SMC gains: proportional, switching, boundary-layer width | – |
| $`K_p, K_i, K_d`$ | PID gains | – |

## 3. Model and parameters

**Assumptions:**
- Rigid body, origin at the centre of gravity; the boat is left–right symmetric, so $`M`$ is diagonal (a standard simplification [3]).
- Calm water: wind, waves and current are unknown disturbances.
- Heave, roll and pitch stay small enough for the linear hydrostatic (metacentric) model.

**Equations of motion** (Fossen [3]; derivation in [docs/theory.md](docs/theory.md)):

```math
M\dot\nu + C(\nu)\,\nu + D(\nu)\,\nu + g(\eta) = \tau + w_{env},\qquad \dot\eta = J(\eta)\,\nu
```

- $`M\dot\nu`$: inertia of the boat plus the water it pushes (added mass).
- $`C(\nu)\nu`$: Coriolis forces from moving in a rotating frame. In yaw it contains the **Munk moment** $`(M_{22}-M_{11})uv`$.
- $`D(\nu)\nu`$: water drag, linear plus quadratic, e.g. $`(X_u+X_{|u|u}|u|)\,u`$ in surge.
- $`g(\eta)`$: **restoring forces** from gravity and buoyancy. If the boat is pushed down, the extra buoyancy $`K_z z`$ pushes it back up. If it rolls or pitches, buoyancy rights it through the metacentric heights:

```math
g(\eta)=\begin{bmatrix}-K_z z\sin\theta\\ K_z z\cos\theta\sin\phi\\ K_z z\cos\theta\cos\phi\\ mg\,\overline{GM}_T\cos\theta\sin\phi\\ mg\,\overline{GM}_L\sin\theta\\ 0\end{bmatrix}
```

- $`\tau=[\tau_u,0,0,0,z_t\tau_u,\tau_r]^T`$: the thrusters give $`\tau_u=T_p+T_s`$ and $`\tau_r=\tfrac B2(T_p-T_s)`$. They sit $`z_t`$ below the centre of gravity, so forward thrust also pitches the bow up.
- $`J(\eta)`$: rotation from the body frame to the earth frame (Euler angles).

| Parameter | Value | Where it comes from |
|---|---|---|
| Mass $`m`$ | 16.9 kg | Boat 14.5 kg [1] + two batteries 2.4 kg [2] |
| Inertia $`I_x, I_y, I_z`$ | 1.34, 2.15, 3.25 kg·m² | Box formulas with $`L`$ = 1.2 m, $`W`$ = 0.93 m [1]; mass height 0.3 m **assumed** |
| Added mass (surge, sway, heave) | 1.56, 21.2, 34.6 kg | **Estimated** with textbook formulas [3, 6, 7] |
| Added inertia (roll, pitch, yaw) | 4.60, 3.48, 1.33 kg·m² | **Estimated** [3, 6] |
| Surge drag $`X_u, X_{\lvert u\rvert u}`$ | 0.46, 6.83 | **Measured on a BlueBoat** [9] |
| Sway drag $`Y_v, Y_{\lvert v\rvert v}`$ | 54.89, 114.30 | **Measured on a BlueBoat** [9] |
| Yaw drag $`N_r, N_{\lvert r\rvert r}`$ | 6.38, 18.76 | **Measured on a BlueBoat** [9] |
| Heave, roll, pitch damping | 236.5, 29.1, 24.1 | **Assumed** damping ratio 0.3 |
| Heave stiffness $`K_z=\rho g A_{wp}`$ | 3020 N/m | Waterplane of two hulls; waterplane coefficient 0.7 **assumed** |
| Metacentric heights $`\overline{GM}_T`$, $`\overline{GM}_L`$ | 2.38 m, 1.73 m | Hull geometry; centre of gravity 0.15 m above keel **assumed** |
| Thrust per thruster | +51.5 / −40.2 N | Manufacturer, 16 V [5] |
| Thruster spacing $`B`$ / depth $`z_t`$ | 0.73 m / 0.15 m | **Assumed** |

The hull geometry (one hull 1.10 m × 0.20 m, block coefficient 0.5) is not published and is **assumed**; it sets the draft (7.7 cm), added mass and hydrostatics. **Sanity check:** the drag at 1 m/s is 7.3 N; a second BlueBoat study [4] measured 7.8 N.

## 4. Open-loop stability (Experiment 1)

Constant thrust of 10 N and 3 N·m, no controller. $`x`$, $`y`$ and $`\psi`$ only drift, so the equilibrium is found for the other 9 states.

- **Equilibrium:** solving the equations from 200 random guesses gives one equilibrium: $`u=1.068`$ m/s, $`v=-0.114`$ m/s, $`r=0.392`$ rad/s, heave $`-0.5`$ mm, roll $`0.0002`$ rad, pitch $`0.006`$ rad. The restoring force is not zero there: the pitch moment of 1.73 N·m balances the bow-up push of the thrusters.
- **Linearization:** all 9 eigenvalues of the Jacobian have negative real parts (slowest $`-1.10\pm0.41j`$; heave, roll and pitch around $`-2.1\pm8.2j`$, $`-2.4\pm7.7j`$, $`-2.4\pm5.6j`$), so the equilibrium is locally stable.
- **Lyapunov:** solving $`A^TP+PA=-I`$ gives $`P`$ with eigenvalues between 0.078 and 13.2, all positive. So $`V=e^TPe`$ is a Lyapunov function and the equilibrium is **locally exponentially stable**. The result is local because the restoring forces contain $`\sin\phi`$ and $`\sin\theta`$.

To check the result in simulation, the boat is started from three different conditions:

| | Case 1 | Case 2 | Case 3 |
|---|---|---|---|
| $`u, v, r`$ | 0, 0, 0 | 2 m/s, 0.5 m/s, 0.5 rad/s | −2 m/s, −1 m/s, −0.5 rad/s |
| Heave $`z`$ | 0 | 3 cm down | 3 cm up |
| Roll $`\phi`$, pitch $`\theta`$ | 0, 0 | 0.2 rad, 0.05 rad | −0.2 rad, −0.05 rad |

All three settle to the same equilibrium.

<p align="center"><img src="results/figures/1_open_loop.png" width="850"></p>

## 5. Sliding mode controller

**Idea.** Define a sliding variable that is zero when the boat does what we want. Here it is simply the error, $`s_u=u-u_d`$, $`s_r=r-r_d`$. Then push $`s`$ to zero with a force larger than anything the unknown model errors and disturbances can produce.

**Control law** (derivation in [docs/theory.md](docs/theory.md)):

```math
\begin{aligned}
\tau_u &= \underbrace{M_{11}\dot u_d + [C\nu + D\nu + g]_{\text{surge}}}_{\text{cancel known physics}}\ \underbrace{-\,M_{11}k_u s_u}_{\text{feedback}}\ \underbrace{-\,M_{11}K_u\,\mathrm{sat}(s_u/\phi_b)}_{\text{robust push}}\\
\tau_r &= M_{66}\dot r_d + [C\nu + D\nu + g]_{\text{yaw}} - M_{66}k_r s_r - M_{66}K_r\,\mathrm{sat}(s_r/\phi_b)
\end{aligned}
```

In surge, $`[C\nu+D\nu+g]_{\text{surge}} = M_{33}qw - M_{22}rv + (X_u+X_{|u|u}|u|)u - K_z z\sin\theta`$. In yaw it is $`(M_{55}-M_{44})pq + (M_{22}-M_{11})uv + (N_r+N_{|r|r}|r|)r`$. These use the nominal model and the measured 6-DOF state.

**Stability (Lyapunov).**
- Let $`\Delta_u`$ be everything the controller doesn't know: the model error plus the disturbance. Take $`V=\tfrac12 M_{11}s_u^2`$. Then

```math
\dot V \le -M_{11}k_u s_u^2 - (M_{11}K_u - |\Delta_u|)\,|s_u|
```

- **If $`M_{11}K_u > |\Delta_u|_{\max}`$**, then $`\dot V<0`$ and the error goes into a thin band $`|s_u|\le\phi_b`$ in finite time and stays there.
- With no model error the error goes exactly to zero.
- $`\mathrm{sat}`$ is used instead of $`\mathrm{sign}`$ so the thrusters don't chatter. The price is a small leftover error inside the band.
- The yaw channel works the same way.
- Sway, heave, roll and pitch are not controlled, but they stay bounded: sway because its drag always opposes it, and heave, roll and pitch because the restoring forces push them back.

**Gains from the stability condition.**
- I computed the largest $`|\Delta|`$ for a boat 20% lighter or heavier, with 20% more or less drag, over the speeds and angles the boat reaches, plus a disturbance of 2 N and 0.5 N·m.
- The result: $`|\Delta_u|_{\max}=12.9`$ N and $`|\Delta_r|_{\max}=8.4`$ N·m.
- So $`K_u=12.9/18.46+0.1=0.80`$ and $`K_r=8.4/4.58+0.1=1.95`$.
- The other gains are $`k_u=1`$, $`k_r=2`$ s⁻¹ (speed) and $`\phi_b=0.05`$ (band width).

## 6. PID baseline

Each channel has its own PID with a filtered derivative and anti-windup. The gains come from pole placement on the linearized channel, $`K_p=2\omega_n(M+K_d)-D`$ and $`K_i=\omega_n^2(M+K_d)`$, with $`\omega_n`$ = 1 rad/s (surge) and 3 rad/s (yaw). These are the fastest values that stay within the thrust limits.

| | $`K_p`$ | $`K_i`$ | $`K_d`$ |
|---|---:|---:|---:|
| Surge | 17.98 | 19.46 | 1.0 |
| Yaw | 12.82 | 45.69 | 0.5 |

## 7. Experiments

Both controllers always use the same 6-DOF boat, starting points, targets, disturbances and thrust limits.

| # | Experiment | What changes | Runs |
|---|---|---|---:|
| 1 | Open loop | 3 starting conditions (velocities, heave, roll, pitch) | 3 |
| 2 | Nominal comparison | 3 starting velocities × 2 controllers | 6 |
| 3 | Survey pattern | Target speed and turn rate change over time | 2 |
| 4a | Wrong mass | Real mass 13.5–26.4 kg (8 values) × 2 controllers | 16 |
| 4b | Long disturbance | 2 load types × 2 controllers, 300 s | 4 |
| 4c | Tight thrust limits | +20 / −10 N per thruster × 2 controllers | 2 |

- The starting velocities $`[u,v,r]`$ are Case 1 $`[0,0,0]`$, Case 2 $`[2,0.5,0.5]`$ and Case 3 $`[-2,-1,-0.5]`$. In Experiments 2–4, heave, roll and pitch start at rest.
- The target is $`u_d=1.5`$ m/s, $`r_d=0.3`$ rad/s.
- Simulations are deterministic, so each run is done once.

## 8. Results

### Experiment 2 – Nominal boat

| | Case 1 SMC | Case 1 PID | Case 2 SMC | Case 2 PID | Case 3 SMC | Case 3 PID |
|---|---:|---:|---:|---:|---:|---:|
| Surge settling (s) | **1.03** | 4.24 | **0.52** | 6.68 | **1.66** | 5.71 |
| Yaw settling (s) | **0.17** | 3.40 | **0.14** | 5.47 | **0.42** | 4.57 |
| Surge overshoot (%) | **0** | 2.5 | **0** | 71.1 | **0** | 8.8 |
| Yaw overshoot (%) | **0** | 16.7 | **0** | 173.1 | **0** | 29.1 |
| Surge RMS error (m/s) | **0.175** | 0.214 | **0.043** | 0.117 | 0.501 | **0.446** |
| Peak surge force (N) | 42.5 | **27.0** | 17.5 | 17.5 | **55.3** | 62.9 |

SMC is faster and never overshoots, because it cancels the known coupling and pushes hard toward zero. PID does not know about the coupling, so in Case 2 the Munk moment pulls the yaw rate far past the target. The cost of SMC is a larger force at the start in Case 1.

<p align="center"><img src="results/figures/2_nominal_errors.png" width="900"></p>
<p align="center"><img src="results/figures/2_nominal_inputs_case3.png" width="650"></p>

**Heave, roll and pitch** (Case 3): these stay small for both controllers. Pitch peaks at 0.04 rad (about 2°), roll stays below 0.002 rad and heave within ±4 mm. While moving, the boat settles slightly bow-up (0.012 rad) because the thrusters sit below the centre of gravity. With SMC these motions settle in about 3 s, compared with about 7 s for PID, because PID's slower surge response keeps disturbing the pitch.

<p align="center"><img src="results/figures/2_nominal_heave_roll_pitch.png" width="650"></p>

### Experiment 3 – Changing target (survey pattern)

The target speed goes 1.0 → 1.5 → 2.0 → 1.0 m/s, with two 180° turns, like a boat mapping a lake.

| After the first 10 s | SMC | PID |
|---|---:|---:|
| Surge RMS error (m/s) | ≈ 0 | 0.091 |
| Yaw RMS error (rad/s) | ≈ 0 | 0.021 |

SMC uses the target's rate of change ($`\dot u_d`$, $`\dot r_d`$) directly, so it keeps up. PID only reacts after an error appears, so it lags in every speed change and turn.

<p align="center"><img src="results/figures/3_survey_tracking.png" width="750"></p>
<p align="center"><img src="results/figures/3_survey_path.png" width="500"></p>

### Experiment 4 – Robustness

**(a) Wrong mass.** Both controllers assume 16.9 kg. A heavier boat also sits deeper, so its added mass and restoring forces change too.

| Real mass (kg) | 13.5 | 16.9 | 20.3 | 23.7 | 26.4 |
|---|---:|---:|---:|---:|---:|
| SMC final yaw error (rad/s) | −0.005 | 0 | 0.009 | 0.023 | 0.039 |
| SMC yaw overshoot (%) | 0 | 0 | 3.0 | 7.7 | 13.0 |
| PID final yaw error (rad/s) | 0 | 0 | 0 | 0 | 0 |
| PID yaw overshoot (%) | 8.3 | 16.7 | 28.0 | 42.7 | 57.2 |

- Inside its design range (13.5–20.3 kg), SMC stays within 0.01 rad/s, as the proof predicts.
- Outside the range the guarantee no longer holds and the error slowly grows.
- PID's integral removes the final error, but its overshoot more than triples.

<p align="center"><img src="results/figures/4a_wrong_mass.png" width="850"></p>

**(b) Long disturbance (300 s).** Errors are measured after 50 s.

| Load | SMC surge / yaw RMS | PID surge / yaw RMS |
|---|---|---|
| Constant (2 N, 1.5 N, 0.5 N·m) + random gusts | **0.0095 / 0.0040** | 0.0237 / 0.0087 |
| Sideways only (3 N + gusts) | **0 / 0** | 0.0042 / 0.0073 |

- SMC's error is less than half of PID's.
- Sideways loads have no effect on SMC, because it measures $`v`$ and cancels every way sway enters surge and yaw.

<p align="center"><img src="results/figures/4b_long_disturbance.png" width="800"></p>

**(c) Tight thrust limits** (+20 / −10 N per thruster, Case 3 start).

| | SMC | PID |
|---|---:|---:|
| Surge / yaw settling (s) | **2.17 / 1.31** | 2.68 / 3.97 |
| Surge / yaw overshoot (%) | **0 / 0** | 2.0 / 11.1 |
| Time at thrust limit (s) | 1.67 | 1.70 |

Both reach the target. SMC still has no overshoot.

<p align="center"><img src="results/figures/4c_thrust_limits.png" width="650"></p>

## 9. Conclusion and limitations

**Strengths of SMC:**
- Faster settling with no overshoot.
- Near-perfect tracking of changing targets.
- About half of PID's error under long disturbances, and full rejection of sideways loads.
- A gain chosen directly from the size of the disturbance it must handle.
- Heave, roll and pitch settle faster than with PID.

**Limitations:**
- Because of the boundary layer, a small error remains under constant loads or model error (below 0.01 rad/s inside the design range). PID's integral removes it completely.
- SMC sometimes needs more thrust at the start (42 vs 27 N in Case 1).
- Outside the design range (for example a 26.4 kg boat) the guarantee no longer holds.
- The open-loop stability result is local, not global.
- Heave, roll and pitch parameters, the added mass and the hull shape are estimates, and everything is simulation only.

**Future work:**
- Add an integral term to the sliding variable.
- Measure the hull geometry, added mass and hydrostatics from the CAD model.
- Test on the real BlueBoat.

## 10. How to run

Requires Python 3.13 with NumPy 2.3.5, SciPy 1.17.0 and Matplotlib 3.10.8.

```bash
git clone https://github.com/Yasamin-Gholami/Advanced-Control-Final-Project-Fall-2026.git
cd Advanced-Control-Final-Project-Fall-2026
pip install -r requirements.txt
python scripts/run_all.py      # about 3.5 minutes, recreates all figures and tables
```

```
src/        model.py (6-DOF boat model, thrusters), controllers.py (SMC, PID), simulate.py, plotting.py
scripts/    exp1_open_loop.py, exp2_nominal.py, exp3_survey.py, exp4_robustness.py, run_all.py
results/    figures/ and tables/ (CSV with all numbers)
docs/       theory.md (full derivations and proofs)
```

## 11. AI use and contributions

**AI tools used:** Claude (Anthropic) helped with code development, debugging and documentation.

**My contributions:** The project scope, simulation studies, and interpretation of results were developed and reviewed by the author.

## References

1. Blue Robotics, *BlueBoat Datasheet* v1.1, 2025. https://bluerobotics.com/wp-content/uploads/2023/03/BLUEBOAT-DATASHEET-v1.1-JAN-2025.pdf
2. Blue Robotics, *BlueBoat Operator's Guide*, "Loading Batteries and Payload." https://bluerobotics.com/?p=179201
3. T. I. Fossen, *Handbook of Marine Craft Hydrodynamics and Motion Control*, 2nd ed., Wiley, 2021.
4. T. Lazouski, C. Sheltraw, A. Papalia, M. Ghaffari, "ASTRA: ASV Simulator for Transferable Realistic Autonomy," arXiv:2611.21789.
5. Blue Robotics, *M200 Motor* and *T200 Thruster* product pages. https://bluerobotics.com/store/thrusters/t200-thruster/
6. D. Clarke, P. Gedling, G. Hine, "The application of manoeuvring criteria in hull design using linear theory," *Trans. RINA*, 1983.
7. H. Söding, "Prediction of ship steering capabilities," *Schiffstechnik*, 1982.
8. K. J. Åström, T. Hägglund, *Advanced PID Control*, ISA, 2006.
9. C. Sheltraw, T. Lazouski, M. Ghaffari, A. Papalia, "Sim-to-Real RL for ASVs using SysID," arXiv:2610.12202.
10. H. K. Khalil, *Nonlinear Systems*, 3rd ed., Prentice Hall, 2002.
11. J.-J. E. Slotine, W. Li, *Applied Nonlinear Control*, Prentice Hall, 1991.
12. W. Gao, J. C. Hung, "Variable structure control of nonlinear systems: a new approach," *IEEE Trans. Industrial Electronics*, 40(1), 1993.
