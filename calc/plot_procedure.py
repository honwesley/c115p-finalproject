"""Figures from the procedure budget: efficiency vs load and loss breakdown by load."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from procedure_budget import MEAS, budget, ORDER, LABEL

CALC_ETA = {10: 72.28, 25: 85.64, 50: 90.28, 75: 91.15, 100: 91.08}   # loss_calculator.py --design
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"]
INK, INK2, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.edgecolor": INK2,
                     "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2})

res = {io: budget(m) for io, m in MEAS.items() if m}
loads = sorted(res)

def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)

# Efficiency vs load
fig, ax = plt.subplots(figsize=(3.4, 2.4), dpi=300)
eta = [100 * res[i]["eta"] for i in loads]
ax.plot(loads, eta, color=SERIES[0], lw=2, marker="o", ms=5, mec="white", mew=1.2,
        label="PLECS procedure", zorder=3)
ax.plot(loads, [CALC_ETA[i] for i in loads], color=INK2, lw=1.2, ls="--", marker="s", ms=3.5,
        label="Analytical calculator", zorder=2)
for x, y in zip(loads, eta):
    ax.annotate(f"{y:.1f}", (x, y), textcoords="offset points", xytext=(0, -12 if x == 10 else 6),
                ha="center", fontsize=7.5, color=INK)
ax.set_xlabel("Load current (A)"); ax.set_ylabel("Efficiency (%)")
ax.set_xticks(loads); ax.set_ylim(65, 95); style(ax)
ax.legend(frameon=False, fontsize=7.5, loc="lower right")
fig.tight_layout(); fig.savefig("eta_vs_load.png"); plt.close(fig)

# Loss breakdown (stacked bars, 2 px surface gaps)
fig, ax = plt.subplots(figsize=(3.6, 2.6), dpi=300)
x = range(len(loads)); bottom = [0.0] * len(loads)
for k, c in zip(ORDER, SERIES):
    v = [res[i][k] for i in loads]
    ax.bar(x, v, 0.6, bottom=bottom, color=c, edgecolor="white", linewidth=0.8, label=LABEL[k])
    bottom = [b + vi for b, vi in zip(bottom, v)]
for xi, t in zip(x, bottom):
    ax.text(xi, t + 0.15, f"{t:.2f}", ha="center", fontsize=7.5, color=INK)
ax.set_xticks(list(x)); ax.set_xticklabels([f"{i}" for i in loads])
ax.set_xlabel("Load current (A)"); ax.set_ylabel("Loss (W)"); ax.set_ylim(0, 11); style(ax)
h, l = ax.get_legend_handles_labels()
ax.legend(h[::-1], l[::-1], frameon=False, fontsize=6.5, loc="upper left", bbox_to_anchor=(1.0, 1.0))
fig.tight_layout(); fig.savefig("loss_breakdown.png"); plt.close(fig)
print("saved")
