"""Experiment 2: SMC vs PID on the nominal boat, 3 starting conditions,
target u_d = 1.5 m/s, r_d = 0.3 rad/s, 20 s."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import matplotlib.pyplot as plt
from controllers import SMC, PID, design_smc_gains
from simulate import simulate, metrics
from plotting import save, write_csv, STYLE, REF

CASES = [(0, 0, 0), (2, 0.5, 0.5), (-2, -1, -0.5)]
K, _ = design_smc_gains()
controllers = [SMC(K), PID()]

rows, runs = [], {}
for i, w0 in enumerate(CASES):
    for c in controllers:
        runs[(i, c.name)] = res = simulate(c, w0=w0)
        for key, val in metrics(res).items():
            rows.append([i + 1, c.name, key, round(float(val), 4)])
write_csv("exp2_nominal.csv", ["Case", "Controller", "Metric", "Value"], rows)

# errors for all three cases side by side
fig, ax = plt.subplots(2, 3, figsize=(17, 8), sharex=True)
for i in range(3):
    for c in controllers:
        res = runs[(i, c.name)]
        ax[0, i].plot(res["t"], res["eu"], label=c.name, **STYLE[c.name])
        ax[1, i].plot(res["t"], res["er"], label=c.name, **STYLE[c.name])
    ax[0, i].set_title(f"Case {i+1}: start {CASES[i]}")
    ax[1, i].set_xlabel("Time (s)")
    for a in ax[:, i]:
        a.axhline(0, **REF)
        a.legend()
ax[0, 0].set_ylabel("Surge error $u-u_d$ (m/s)")
ax[1, 0].set_ylabel("Yaw-rate error $r-r_d$ (rad/s)")
fig.suptitle("Tracking errors, nominal boat")
save(fig, "2_nominal_errors.png")

# thrust used in the hardest case (case 3)
fig, ax = plt.subplots(2, 1, figsize=(11, 7.5), sharex=True)
for c in controllers:
    res = runs[(2, c.name)]
    ax[0].plot(res["t"], res["tau_u"], label=c.name, **STYLE[c.name])
    ax[1].plot(res["t"], res["tau_r"], label=c.name, **STYLE[c.name])
ax[0].set_ylabel(r"Surge force $\tau_u$ (N)")
ax[1].set_ylabel(r"Yaw moment $\tau_r$ (N·m)")
ax[1].set_xlabel("Time (s)")
for a in ax:
    a.legend()
fig.suptitle("Control inputs, Case 3")
save(fig, "2_nominal_inputs_case3.png")

# heave, roll and pitch in the hardest case (not controlled; restoring forces keep them small)
fig, ax = plt.subplots(3, 1, figsize=(11, 9), sharex=True)
for c in controllers:
    res = runs[(2, c.name)]
    for a, key in zip(ax, ["z", "phi", "theta"]):
        a.plot(res["t"], res[key], label=c.name, **STYLE[c.name])
for a, lab in zip(ax, ["Heave $z$ (m, down +)", r"Roll $\phi$ (rad)", r"Pitch $\theta$ (rad)"]):
    a.set_ylabel(lab)
    a.legend()
ax[-1].set_xlabel("Time (s)")
fig.suptitle("Heave, roll and pitch, Case 3")
save(fig, "2_nominal_heave_roll_pitch.png")
