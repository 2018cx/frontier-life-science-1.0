from get import *
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy.ndimage import uniform_filter1d

keys = list(json.load(open(O / "mz.json")))
meta = json.load(open(R / "mw_factors.json"))
v = pd.read_table(O / "wide.tsv")
fig, axs = plt.subplots(1, 3, figsize=(12, 4.35))
fig.subplots_adjust(bottom=0.22, top=0.73, left=0.073, right=0.986, wspace=0.32)
fig.text(
    0.04,
    0.91,
    "Mouse liver LC–MS: parent-compatible ions separate the arms",
    size=16,
    color="#1a3346",
    weight="bold",
)
fig.text(
    0.04,
    0.83,
    "ST003376  /  positive MS1, ±12 ppm    •    One point per sample; bars show medians. Pooled across genotypes.",
    size=10,
    color="#354b5c",
)
colors = {False: "#7990a9", True: "#007d73"}
rng = np.random.default_rng(178)
for i, (ax, cols, title) in enumerate(
    zip(
        axs,
        [
            ["parent_H", "parent_NH4", "parent_Na"],
            ["thio_H", "thio_NH4", "thio_Na", "thio_2H"],
            ["thio_H", "thio_NH4", "thio_Na", "thio_2H"],
        ],
        [
            "Parent mass windows",
            "Proposed thioester windows",
            "Thioester window apex times",
        ],
    )
):
    for j, k in enumerate(cols):
        for drug in [False, True]:
            y = v[(v.ion == k) & (v.drug == drug)]
            x = j + (-0.17 if not drug else 0.17)
            u = np.log10(1 + y.peak) if i < 2 else y.rt[y.peak > 0] / 60
            ax.scatter(
                x + rng.uniform(-0.075, 0.075, len(u)),
                u,
                s=21,
                c=colors[drug],
                alpha=0.8,
                lw=0,
                label=("Drug" if drug else "Vehicle") if not j else None,
            )
            ax.plot([x - 0.105, x + 0.105], [np.median(u)] * 2, color="#162c3e", lw=2)
    ax.spines[:].set_visible(False)
    ax.grid(axis="y", color="#dfebed")
    ax.set_axisbelow(True)
    ax.tick_params(length=0)
    ax.set_xticks(range(len(cols)), ["H⁺", "NH₄⁺", "Na⁺", "2H⁺"][: len(cols)])
    ax.set_title(title, weight="bold", color="#1a3346", fontsize=11)
    ax.set_ylabel("log₁₀(1 + peak intensity)" if i < 2 else "Minutes, nonzero peaks")
    ax.set_ylim((0, 7.4) if i < 2 else (0, 36))
axs[0].legend(frameon=False, ncol=2, loc="lower center", fontsize=9)
fig.text(
    0.04,
    0.056,
    "Similar mass does not establish identity. The sodium window has a reproducible peak in vehicle as well as treated livers.",
    color="#354b5c",
    size=10,
)
fig.savefig(O / "ms.png", dpi=165)
print(
    v.query('ion in ["parent_H","parent_NH4","parent_Na","thio_H","thio_Na"]')
    .groupby(["ion", "drug"])
    .agg(
        {"peak": ["count", "median", "min", "max"], "rt": "median", "isotope": "median"}
    )
    .to_string()
)
print("retention + density files", len(list(R.glob("*.wide.npz"))))
