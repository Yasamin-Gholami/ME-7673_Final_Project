"""Plot style: big fonts, thick lines, colour-blind-safe colours,
different line styles so SMC and PID are clear even in black and white."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FIG = Path(__file__).resolve().parents[1] / "results" / "figures"
TAB = Path(__file__).resolve().parents[1] / "results" / "tables"
FIG.mkdir(parents=True, exist_ok=True)
TAB.mkdir(parents=True, exist_ok=True)

STYLE = {"SMC": dict(color="#0072B2", ls="-"), "PID": dict(color="#D55E00", ls="--")}
REF = dict(color="black", ls=":", lw=2.2)

plt.rcParams.update({
    "font.size": 15, "axes.labelsize": 16, "axes.titlesize": 16, "legend.fontsize": 13,
    "xtick.labelsize": 14, "ytick.labelsize": 14, "figure.titlesize": 18,
    "lines.linewidth": 2.8, "axes.grid": True, "grid.alpha": 0.4,
    "savefig.dpi": 200, "savefig.bbox": "tight",
})


def save(fig, name):
    fig.tight_layout()
    fig.savefig(FIG / name)
    plt.close(fig)


def write_csv(name, header, rows):
    import csv
    with open(TAB / name, "w", newline="") as f:
        csv.writer(f).writerows([header, *rows])
