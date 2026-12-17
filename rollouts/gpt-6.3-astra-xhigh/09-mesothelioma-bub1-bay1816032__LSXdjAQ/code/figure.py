from pathlib import Path
import os, numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from matplotlib.lines import Line2D

os.chdir("/app/analysis")
mpl.rcParams.update(
    {
        "font.size": 10,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.spines.left": False,
        "axes.axisbelow": True,
        "axes.edgecolor": "#9eacb8",
        "axes.labelcolor": "#263d4c",
        "text.color": "#182e42",
        "xtick.color": "#425969",
        "ytick.color": "#425969",
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.titlepad": 14,
        "font.family": "DejaVu Sans",
        "axes.grid": False,
        "ytick.major.size": 0,
    }
)
navy = "#163958"
sea = "#00796f"
amber = "#c15a22"
grey = "#7893a7"
bg = "#e5ebef"
rng = np.random.default_rng(3)
fig, axs = plt.subplots(2, 2, figsize=(12, 8.7))
fig.subplots_adjust(
    left=0.12, right=0.97, bottom=0.1, top=0.89, wspace=0.30, hspace=0.55
)
fig.text(
    0.055,
    0.952,
    "BUB1 loss and BAY-1816032 exposure measure different things",
    fontsize=18,
    weight="bold",
)
M = pd.read_table("fitness.tsv", index_col=0)
T = M[M.group == "MPM"].copy()
a = axs[0, 0]
a.set_title("A   BUB1 guide depletion after 21 days")
for i, (label, key) in enumerate(
    [("Other cancers", "other"), ("Non-cancer*", "noncancer"), ("MPM", "MPM")]
):
    z = M.loc[M.group == key, "BUB1"]
    color = sea if key == "MPM" else navy if key == "noncancer" else grey
    lo, hi = z.quantile([0.25, 0.75])
    a.scatter(
        z,
        i + rng.uniform(-0.19, 0.19, len(z)),
        s=20 if i else 6,
        alpha=0.7 if i else 0.18,
        color=color,
        lw=0,
    )
    a.plot([lo, hi], [i, i], lw=3.5, color=color)
    a.scatter(z.median(), i, s=48, edgecolors="white", facecolors=color, zorder=4)
    a.text(-1.87, i - 0.31, f"n = {len(z):,}", size=8.5, color=color)
a.axvline(0, color=grey, ls=":")
a.axvline(-1, color=grey, ls=":")
a.set(
    yticks=[0, 1, 2],
    yticklabels=["Other cancers", "Non-cancer*", "MPM"],
    xlabel="Scaled CRISPR effect   (more depletion ←)",
    xlim=(-2.1, 1.5),
    ylim=(-0.5, 2.5),
)
a.xaxis.grid(True, color=bg)
print(
    "A points out of range",
    sum((M.BUB1 < -2.1) | (M.BUB1 > 1.5)),
    M.BUB1.min(),
    M.BUB1.max(),
)
a = axs[0, 1]
a.set_title("B   Chromosome imbalance in MPM")
a.scatter(T.arms_baseline, T.BUB1, color=sea, edgecolors="white", s=56)
a.set(
    xlabel="Altered autosomal arms per model",
    ylabel="Scaled BUB1 effect",
    ylim=(-1.1, -0.18),
    xlim=(-0.5, 39.5),
)
a.yaxis.grid(True, color=bg)
a.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=7))
for l in ["Mero-82", "MSTO-211H", "LO68", "NCI-H2452"]:
    r = T[T.CellLineName == l].iloc[0]
    a.annotate(
        l,
        (r.arms_baseline, r.BUB1),
        xytext=(4, 7),
        textcoords="offset points",
        fontsize=9,
    )
a.text(
    0.02,
    0.93,
    "Spearman ρ = 0.10   ·   n = 19",
    transform=a.transAxes,
    color=sea,
    fontsize=10,
)
a = axs[1, 0]
a.set_title("C   BUB1 perturbation versus Renilla control")
D = pd.read_table("RNA_DE.tsv").dropna(subset=["symbol"]).set_index("symbol")
from panels import panels

for i, (label, genes) in enumerate(
    [
        ("BUB1", ["BUB1"]),
        ("Checkpoint", panels["SAC"]),
        ("Mitosis", panels["mitosis"]),
        ("Replication", panels["replication"]),
    ]
):
    v = D.loc[genes, ["H2052", "H2452", "H28"]].median().values
    xs = np.arange(3) + (i - 1.5) * 0.17
    a.bar(xs, v, width=0.153, color=[navy, sea, amber, grey][i], label=label)
a.axhline(0, color=grey, lw=1)
a.set(
    xticks=[0, 1, 2],
    xticklabels=["H2052", "H2452", "H28"],
    ylabel="Median log₂ RNA fold change",
    ylim=(-2.55, 0.27),
)
a.yaxis.grid(True, color=bg)
a.legend(frameon=False, loc="lower right", fontsize=9, ncol=1)
a = axs[1, 1]
a.set_title("D   NCI-H226 growth response to BAY-1816032")
Y = pd.read_table("DTP_growth.tsv", index_col=0)
ht = pd.read_table("HTS_bay.tsv")
L = Y.loc["NCI-H226"].values[:5]
xs = np.arange(5)
a.plot(xs, L, "o-", color=navy, label="DTP series")
for (ex, d), c in zip(ht[ht.CELLNAME == "NCI-H226"].groupby("EXPID"), [sea, amber]):
    a.plot(xs, d.sort_values("LCONC").M_GIPRCNT, "o-", color=c, label="HTS " + ex)
a.axhline(0, color=grey, ls=":")
a.set(
    xticks=xs,
    xticklabels=["0.01", "0.1", "1", "10", "100"],
    xlabel="Concentration (µM, log spacing)",
    ylabel="Growth (% of control)",
    ylim=(-88, 118),
)
a.yaxis.grid(True, color=bg)
a.legend(frameon=False, loc="lower left", fontsize=8.5)
fig.text(
    0.055,
    0.021,
    "* Non-mesothelial models. Bars in A mark interquartile ranges. D measures cell growth, not BUB1 catalytic activity.",
    fontsize=9,
    color="#556b7b",
)
fig.savefig("../proof/evidence.png", dpi=175)
fig.savefig("/tmp/figure.png", dpi=95)
