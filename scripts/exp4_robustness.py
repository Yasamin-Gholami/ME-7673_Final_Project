"""Experiment 4: robustness.
 (a) wrong mass: the real boat weighs 13.5-27 kg, both controllers assume 16.9 kg
 (b) long disturbance: 300 s of constant load + random gusts, and a sideways-only load
 (c) tight thrust limits: +20 N / -10 N per thruster instead of +51.5 / -40.2 N"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import matplotlib.pyplot as plt
from model import make_boat, M_NOM, T_FWD_LOW, T_REV_LOW
from controllers import SMC, PID, design_smc_gains
from simulate import simulate, metrics, gust_load
from plotting import save, write_csv, STYLE, REF

K, _ = design_smc_gains()
controllers = [SMC(K), PID()]

# ---- (a) wrong mass, start from rest, 40 s
masses = [13.5, 15.2, 16.9, 18.6, 20.3, 22.0, 23.7, 26.4]
rows = []
for m in masses:
    for c in controllers:
        r = metrics(simulate(c, boat=make_boat(m), t_end=40))
        rows.append([m, c.name, r["Final surge error (m/s)"], r["Final yaw error (rad/s)"],
                     r["Surge overshoot (%)"], r["Yaw overshoot (%)"], r["Peak surge force (N)"]])
write_csv("exp4a_mass.csv", ["True mass (kg)", "Controller", "Final surge error (m/s)",
                             "Final yaw error (rad/s)", "Surge overshoot (%)",
                             "Yaw overshoot (%)", "Peak surge force (N)"], rows)

fig, ax = plt.subplots(1, 2, figsize=(15, 5.5))
for c in controllers:
    sel = [r for r in rows if r[1] == c.name]
    ax[0].plot([r[0] for r in sel], [r[3] for r in sel], marker="o", ms=9, label=c.name, **STYLE[c.name])
    ax[1].plot([r[0] for r in sel], [r[5] for r in sel], marker="o", ms=9, label=c.name, **STYLE[c.name])
for a, lab in zip(ax, ["Final yaw-rate error (rad/s)", "Yaw overshoot (%)"]):
    a.axvspan(0.8 * M_NOM, 1.2 * M_NOM, color="grey", alpha=0.15, label="SMC design range (±20 %)")
    a.set_xlabel("Real mass (kg)  [controllers assume 16.9 kg]")
    a.set_ylabel(lab)
    a.legend()
fig.suptitle("Wrong mass")
save(fig, "4a_wrong_mass.png")

# ---- (b) long disturbances, 300 s, start from rest, statistics after 50 s
loads = {"Constant + gusts": gust_load(300, mean=(2, 1.5, 0.5), std=(2, 1.5, 0.5), seed=2),
         "Sideways only": gust_load(300, mean=(0, 3, 0), std=(0, 2, 0), seed=3)}
rows, keep = [], {}
for lname, load in loads.items():
    for c in controllers:
        res = simulate(c, t_end=300, load=load, dt=0.05)
        late = res["t"] > 50
        rows.append([lname, c.name, np.sqrt(np.mean(res["eu"][late]**2)),
                     np.sqrt(np.mean(res["er"][late]**2)), np.max(np.abs(res["eu"][late])),
                     np.max(np.abs(res["er"][late])), np.max(np.abs(res["tau_u"]))])
        keep[(lname, c.name)] = res
write_csv("exp4b_disturbance.csv", ["Load", "Controller", "Surge RMS error (m/s)",
                                    "Yaw RMS error (rad/s)", "Max surge error (m/s)",
                                    "Max yaw error (rad/s)", "Peak surge force (N)"], rows)

fig, ax = plt.subplots(2, 1, figsize=(13, 7.5), sharex=True)
for c in controllers:
    res = keep[("Constant + gusts", c.name)]
    ax[0].plot(res["t"], res["eu"], lw=2, label=c.name, **STYLE[c.name])
    ax[1].plot(res["t"], res["er"], lw=2, label=c.name, **STYLE[c.name])
ax[0].set_ylim(-0.15, 0.15)
ax[1].set_ylim(-0.06, 0.06)
ax[0].set_ylabel("Surge error (m/s)")
ax[1].set_ylabel("Yaw-rate error (rad/s)")
ax[1].set_xlabel("Time (s)")
for a in ax:
    a.axhline(0, **REF)
    a.legend(loc="upper right")
fig.suptitle("300 s with constant load + random gusts")
save(fig, "4b_long_disturbance.png")

# ---- (c) tight thrust limits, case 3 start, 20 s
rows, keep = [], {}
for c in controllers:
    keep[c.name] = res = simulate(c, w0=(-2, -1, -0.5), limits=(T_REV_LOW, T_FWD_LOW))
    m = metrics(res)
    rows.append([c.name, m["Surge settling time (s)"], m["Yaw settling time (s)"],
                 m["Surge overshoot (%)"], m["Yaw overshoot (%)"], m["Surge RMS error (m/s)"],
                 m["Time at thrust limit (s)"]])
write_csv("exp4c_thrust_limits.csv", ["Controller", "Surge settling (s)", "Yaw settling (s)",
                                      "Surge overshoot (%)", "Yaw overshoot (%)",
                                      "Surge RMS error (m/s)", "Time at thrust limit (s)"], rows)

fig, ax = plt.subplots(2, 1, figsize=(11, 7.5), sharex=True)
for c in controllers:
    res = keep[c.name]
    ax[0].plot(res["t"], res["u"], label=c.name, **STYLE[c.name])
    ax[1].plot(res["t"], res["Tp"], label=f"{c.name} port", **STYLE[c.name])
    ax[1].plot(res["t"], res["Ts"], color=STYLE[c.name]["color"], ls=":", label=f"{c.name} starboard")
ax[0].axhline(1.5, **REF, label="Target")
for y in (T_FWD_LOW, -T_REV_LOW):
    ax[1].axhline(y, color="#CC79A7", ls="-.", lw=2)
ax[0].set_ylabel("Surge $u$ (m/s)")
ax[1].set_ylabel("Thruster force (N)")
ax[1].set_xlabel("Time (s)")
for a in ax:
    a.legend(ncol=2, fontsize=12)
fig.suptitle("Tight thrust limits (+20 / −10 N per thruster)")
save(fig, "4c_thrust_limits.png")
