from pathlib import Path
import os
import numpy as np, pandas as pd
import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt

os.chdir(Path(__file__).resolve().parent)


def tab(s):
    return pd.read_csv(f"tables/{s}.tsv", sep="\t")


fig, (ax, ay) = plt.subplots(
    1, 2, figsize=(12, 5.1), gridspec_kw={"width_ratios": [1.05, 1]}
)
fig.subplots_adjust(left=0.16, right=0.976, bottom=0.22, top=0.78, wspace=0.30)
dark = "#152C40"
blue = "#196380"
teal = "#007E73"
orange = "#C35E26"
gray = "#647684"
mpl.rcParams["font.family"] = "DejaVu Sans"
for a in [ax, ay]:
    a.spines[["top", "right", "left"]].set_visible(False)
    a.spines["bottom"].set_color("#9aabba")
    a.tick_params(labelsize=9, colors=dark, length=0, pad=6)
    a.set_axisbelow(True)
d = tab("screens")
m = d.query('kind=="KO" and gene=="AAK1" and n>=3')
g = tab("guides")
s = d[d.gene == "ACE2"].set_index("name")
y = np.arange(len(m))[::-1]
ax.axvline(0, color="#9BA9B5", lw=1)
ax.grid(axis="y", color="#e7edf2")
for i, r in zip(y, m.itertuples()):
    a = g.query('name==@r.name and gene=="AAK1" and pass_filter')
    ax.scatter(
        a.log2,
        i + np.linspace(-0.12, 0.12, len(a)),
        s=24,
        facecolors="#A1C7CE",
        edgecolors="white",
        linewidths=0.6,
        label="AAK1 guides" if i == 6 else "",
    )
    ax.scatter(
        r.effect, i, s=50, marker="D", c=teal, label="AAK1 median" if i == 6 else ""
    )
    ax.scatter(
        s.loc[r.name, "effect"],
        i,
        marker="|",
        s=110,
        c=orange,
        lw=2.3,
        label="ACE2 median" if i == 6 else "",
    )
ax.set_yticks(
    y,
    [
        t.replace("_", "  ·  ").replace("Calu3", "Calu-3").replace("Huh75", "Huh-7.5")
        for t in m.name
    ],
)
ax.set_ylim(-0.6, 6.6)
ax.set_xlabel("Log₂ enrichment relative to control guides", color=dark, labelpad=10)
ax.legend(
    ncols=3,
    fontsize=8,
    loc="lower center",
    bbox_to_anchor=(0.5, 1.015),
    frameon=False,
    handletextpad=0.35,
    columnspacing=1.1,
)
ax.set_title(
    "A   Survival after infection",
    loc="left",
    color=dark,
    weight="bold",
    pad=40,
    fontsize=13,
)
co = tab("comparators").query('gene=="AAK1"')
dose = tab("dose")
x = np.log10(dose.nM.clip(lower=1))
fit = tab("hill").iloc[0]
t = np.logspace(0.477, 4.477, 300)
ay.plot(
    np.log10(t),
    fit.bottom + (fit.top - fit.bottom) / (1 + (t / fit.midpoint_nM) ** fit.slope),
    color=teal,
    lw=2,
)
for c, col, marker in zip(co.itertuples(), [teal, gray, orange], ["o", "s", "^"]):
    ay.plot(
        x,
        list(c)[4:],
        lw=0 if c.drug == "Baricitinib" else 1,
        color=col,
        marker=marker,
        ms=6,
        mec="white",
        mew=0.55,
        label=c.drug,
    )
ay.set_ylim(0, 1.65)
ay.grid(axis="y", color="#e7edf2")
ay.set_xticks(x, ["DMSO", "3", "10", "30", "100", "300", "1k", "3k", "30k"])
ay.set_ylabel("AAK1 signal relative to vehicle", color=dark, labelpad=9)
ay.set_xlabel("Competitor (nM), log scale after vehicle", color=dark, labelpad=10)
ay.legend(
    ncols=3,
    fontsize=8,
    loc="lower center",
    bbox_to_anchor=(0.5, 1.015),
    frameon=False,
    handletextpad=0.35,
    columnspacing=1,
)
ay.set_title(
    "B   AAK1 recovery from human lysate",
    loc="left",
    color=dark,
    weight="bold",
    pad=40,
    fontsize=13,
)
fig.text(
    0.015,
    0.036,
    "A: GEO series numbers; points show guides, not biological replicates.     B: PRIDE PXD005336; normalized within each drug series. Curve: baricitinib Hill fit.",
    color=gray,
    fontsize=8.5,
)
fig.savefig("figures/links.png", dpi=180)
fig.savefig("/tmp/links.png", dpi=90)
