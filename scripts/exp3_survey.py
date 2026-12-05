"""Experiment 3: changing targets. A lawnmower survey: the desired speed
and turn rate change over time (two U-turns). Start from rest, 80 s."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import matplotlib.pyplot as plt
from controllers import SMC, PID, design_smc_gains
from simulate import simulate, survey_ref
from plotting import save, write_csv, STYLE, REF

K, _ = design_smc_gains()
ref = survey_ref()
runs = {c.name: simulate(c, t_end=80, ref=ref) for c in [SMC(K), PID()]}

rows = []
for name, res in runs.items():
    late = res["t"] > 10                         # ignore the start-up from rest
    rows.append([name, np.sqrt(np.mean(res["eu"][late]**2)), np.sqrt(np.mean(res["er"][late]**2)),
                 np.max(np.abs(res["eu"][late])), np.max(np.abs(res["er"][late])),
                 np.max(np.abs(res["tau_u"]))])
write_csv("exp3_survey.csv", ["Controller", "Surge RMS error after 10 s (m/s)",
                              "Yaw RMS error after 10 s (rad/s)", "Max surge error after 10 s",
                              "Max yaw error after 10 s", "Peak surge force (N)"], rows)
for r in rows:
    print(r)

fig, ax = plt.subplots(2, 1, figsize=(12, 8), sharex=True)
any_res = runs["SMC"]
ax[0].plot(any_res["t"], any_res["ud"], **REF, label="Target $u_d$")
ax[1].plot(any_res["t"], any_res["rd"], **REF, label="Target $r_d$")
for name, res in runs.items():
    ax[0].plot(res["t"], res["u"], label=name, **STYLE[name])
    ax[1].plot(res["t"], res["r"], label=name, **STYLE[name])
ax[0].set_ylabel("Surge $u$ (m/s)")
ax[1].set_ylabel("Yaw rate $r$ (rad/s)")
ax[1].set_xlabel("Time (s)")
for a in ax:
    a.legend(loc="lower right")
fig.suptitle("Survey pattern: following a changing target")
save(fig, "3_survey_tracking.png")

fig, ax = plt.subplots(figsize=(9, 8))
for name, res in runs.items():
    ax.plot(res["y"], res["x"], label=name, **STYLE[name])
ax.plot(0, 0, "ko", ms=10, label="Start")
ax.set_xlabel("East position (m)")
ax.set_ylabel("North position (m)")
ax.set_aspect("equal", adjustable="datalim")
ax.legend()
fig.suptitle("Survey pattern: path on the water")
save(fig, "3_survey_path.png")
