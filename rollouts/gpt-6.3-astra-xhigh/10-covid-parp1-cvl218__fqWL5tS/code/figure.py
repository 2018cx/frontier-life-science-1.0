from pathlib import Path
import numpy as np, pandas as pd, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

p = Path(__file__).resolve().parent / "results"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#a9b6c1",
        "text.color": "#172c3d",
        "axes.labelcolor": "#172c3d",
        "xtick.color": "#364c5c",
        "ytick.color": "#364c5c",
        "savefig.facecolor": "white",
    }
)
fig = plt.figure(figsize=(13.5, 8.6))
grid = fig.add_gridspec(
    2,
    2,
    left=0.125,
    right=0.965,
    bottom=0.11,
    top=0.87,
    hspace=0.59,
    wspace=0.38,
    width_ratios=[1.13, 1],
)
fig.text(
    0.025,
    0.956,
    "PARP1 abundance and the immune response diverge",
    weight="bold",
    size=19,
)
fig.text(
    0.025,
    0.919,
    "Signals reflect gene or protein abundance. None measures poly(ADP-ribose) synthesis.",
    size=11,
    color="#4a6375",
)


def title(ax, t):
    ax.set_title(t, loc="left", fontweight="bold", fontsize=12, pad=12)


ax = fig.add_subplot(grid[0, 0])
t = pd.read_csv(p / "cell.tsv", sep="\t")
t = t[t.group.str.contains("SARS")].pivot(index="group", columns="g", values="b")
t = t.loc[
    [f"S{i}_SARS-CoV-2" for i in [1, 2, 5, 6, 7, 16]],
    ["PARP1", "AIFM1", "IFN_PARPs", "IFN", "Inflam"],
]
cmap = LinearSegmentedColormap.from_list(
    "r", ["#166688", "#f4f6f6", "#d27c37", "#912920"]
)
a = ax.imshow(
    t.values, aspect="auto", cmap=cmap, norm=TwoSlopeNorm(0, vmin=-1.6, vmax=5)
)
ax.set_xticks(range(5), ["PARP1", "AIFM1", "PARP9/12/14", "IFN", "Inflam."])
ax.set_yticks(
    range(6), ["NHBE 1", "A549 2", "A549 5", "A549-ACE2 6", "Calu-3 7", "A549-ACE2 16"]
)
ax.tick_params(length=0, pad=6)
title(ax, "A   Airway RNA · infection minus mock")
for i, j in np.ndindex(t.shape):
    ax.text(
        j,
        i,
        f"{t.values[i, j]:+.2f}",
        ha="center",
        va="center",
        fontsize=10,
        color="white" if t.values[i, j] < -0.84 or t.values[i, j] > 2.55 else "#142b3a",
        weight="bold" if j == 0 else "normal",
    )
ax.set_xlabel(
    "Mean difference in log₂ normalized RNA · series numbers at left",
    labelpad=8,
    fontsize=9,
)
ax = fig.add_subplot(grid[0, 1])
z = pd.read_csv(p / "protein.tsv", sep="\t")
z = z[(z.data == "LFQ") & (z.test == "vs_control")]
title(ax, "B   Calu-3 protein · infection minus control")
ax.axhline(0, color="#8798a5", lw=1, ls="--")
for g, d, col in [("PARP1", -0.09, "#176784"), ("MX1", 0.09, "#b54425")]:
    q = z[z.g == g].sort_values("t")
    idx = np.arange(4) + d
    ax.errorbar(
        idx,
        q.b,
        yerr=[q.b - q.lo, q.hi - q.b],
        label=g,
        color=col,
        capsize=3,
        fmt="o",
        lw=1.6,
    )
    print(g, q[["t", "n1", "n0", "b", "lo", "hi"]].round(3).to_string(index=False))
ax.set_xticks(range(4), ["2 h", "6 h", "10 h", "24 h"])
ax.set_xlim(-0.45, 3.45)
ax.set_ylabel("Difference in log₂ LFQ (95% CI)")
ax.legend(loc="upper left", frameon=False, ncol=2, fontsize=9)
ax.set_xlabel("Time after exposure", fontsize=9)
ax = fig.add_subplot(grid[1, 0])
title(ax, "C   Blood PARP1 RNA · severity within COVID")
b = pd.read_csv(p / "blood.tsv", sep="\t")
b = b[(b.series == 157103) & (b.g == "PARP1")]
ax.axvline(0, color="#8798a5", lw=1, ls="--")
for i, test in enumerate(["ICU", "vent"]):
    for j, (k, name, col) in enumerate(
        [
            ("clinical", "Clinical covariates", "#176784"),
            ("mix", "+ lineage markers", "#b54425"),
        ]
    ):
        r = b[(b.test == test) & (b.model == k)].iloc[0]
        ax.errorbar(
            r.b,
            1 - i + 0.12 - 0.24 * j,
            xerr=[[r.b - r.lo], [r.hi - r.b]],
            color=col,
            fmt="o",
            capsize=3,
            label=name if i == 0 else None,
            lw=1.8,
        )
ax.set_yticks([1, 0], ["ICU", "Ventilation"])
ax.set_ylim(-0.45, 1.65)
ax.legend(loc="upper left", frameon=False, ncol=2, fontsize=9)
ax.set_xlabel("Yes minus no, log₂ normalized RNA (95% CI)", fontsize=9)
ax.set_xlim(-0.7, 0.31)
ax = fig.add_subplot(grid[1, 1])
title(ax, "D   Lung lavage · myeloid pseudobulk")
t = pd.read_csv(p / "BAL_samples.tsv", sep="\t").query('gate=="my"')
for g, col, m in [
    ("healthy", "#798794", "s"),
    ("mild", "#176784", "o"),
    ("severe", "#b54425", "^"),
]:
    b = t[t.group == g]
    ax.scatter(
        b.Inflam,
        b.PARP1,
        label=g.title(),
        marker=m,
        color=col,
        s=56,
        edgecolor="white",
        lw=0.8,
    )
ax.set_ylim(3.55, 5.95)
ax.legend(frameon=False, ncol=3, fontsize=9, loc="upper left")
ax.set_ylabel("PARP1 · log₂(CPM + 1)")
ax.set_xlabel("Inflammatory score · mean log₂(CPM + 1)", fontsize=9)
fig.text(
    0.025,
    0.028,
    "A  GSE147507      B  PXD024883      C  GSE157103      D  GSE145926, each point is one donor.   Axes and normalization differ by panel.",
    size=9,
    color="#4a6375",
)
fig.savefig(p / "evidence.png", dpi=160)
fig.savefig(p / "evidence.pdf")
fig.savefig("/tmp/panel.png", dpi=85)
