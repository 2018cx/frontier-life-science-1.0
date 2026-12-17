from common import *
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import ScalarFormatter

plt.rcParams.update(
    {
        "font.size": 9,
        "axes.titleweight": "bold",
        "axes.labelcolor": "#283d4b",
        "axes.edgecolor": "#9eabb7",
        "xtick.color": "#34465a",
        "ytick.color": "#34465a",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.spines.left": False,
        "axes.axisbelow": True,
        "figure.dpi": 130,
    }
)
fig, axs = plt.subplots(2, 2, figsize=(10.7, 8.3), layout="constrained")
rng = np.random.default_rng(99)
styles = {
    "WT": ("#7a899a", "o", "No EGFR call"),
    "del19": ("#037c77", "s", "Exon 19 deletion"),
    "L858R": ("#c04820", "^", "L858R ± T790M"),
}
s = pd.read_csv(tab / "linked.csv", index_col=0).query("primary")
for ax, met, title in [
    (axs[0, 0], "Avana_effect", "A   EGFR guide depletion"),
    (axs[0, 1], "Chronos", "B   DepMap gene effect"),
]:
    for j, (group, (c, shape, label)) in enumerate(styles.items()):
        a = s[s.group == group].dropna(subset=[met])
        y = a[met].values
        x = j + rng.uniform(-0.14, 0.14, len(a))
        ax.scatter(
            x,
            y,
            s=24 if j == 0 else 44,
            marker=shape,
            color=c,
            edgecolors="white",
            linewidth=0.45,
            zorder=3,
        )
        if j == 0:
            ax.plot([-0.23, 0.23], [np.median(y)] * 2, color="#15283f", lw=2, zorder=4)
        for xx, yy, n in zip(x, y, a.StrippedCellLineName):
            if n in ["HCC827", "PC14", "NCIH1975", "NCIH1666"]:
                dx, dy = {
                    "HCC827": (8, -1 if met == "Chronos" else 4),
                    "PC14": (8, -10),
                    "NCIH1975": (-10, 2),
                    "NCIH1666": (9, -5),
                }[n]
                ax.annotate(
                    n.replace("NCI", ""),
                    (xx, yy),
                    xytext=(dx, dy),
                    textcoords="offset points",
                    color=c,
                    ha="right" if dx < 0 else "left",
                    fontsize=8,
                )
    ax.set_xticks([0, 1, 2], ["No EGFR call", "Exon 19 del", "L858R + T790M"])
    ax.set_xlim(-0.45, 2.41)
    ax.set_title(title, loc="left", pad=9)
    ax.set_ylabel(
        "Centered log₂ fold change" if met == "Avana_effect" else "Chronos score"
    )
    ax.grid(axis="y", color="#e6ebef")
    ax.axhline(0, c="#8191a3", lw=0.8)
    ax.margins(y=0.13)
pr = pd.read_csv(tab / "prism_auc.csv").query(
    'primary and minRep>=2 and drug=="osimertinib" and screen=="MTS010"'
)
gd = pd.read_csv(tab / "gdsc_lines.csv").query("primary")
for ax, d, x, title in [
    (
        axs[1, 0],
        pr,
        np.array([0.00061, 0.00244, 0.00977, 0.0391, 0.15625, 0.625, 2.5, 10]),
        "C   PRISM barcode signal",
    ),
    (axs[1, 1], gd, np.geomspace(0.00100053, 1, 7), "D   GDSC luminescence"),
]:
    cols = ["v" + str(i) for i in range(len(x))]
    q = d[d.group == "WT"][cols].quantile([0.25, 0.5, 0.75]).values
    ax.fill_between(x, q[0], q[2], color="#dce2eb", label="No call · middle 50%")
    ax.plot(x, q[1], lw=2, c="#526579", label="No call · median")
    for _, r in d[d.mut].iterrows():
        color, mk, _ = styles[r.group]
        ax.plot(
            x,
            r[cols].values.astype(float),
            marker=mk,
            c=color,
            ms=4,
            lw=1.6,
            ls={"HCC4006": ":", "NCIH3255": "--", "PC14": "--"}.get(
                r.StrippedCellLineName, "-"
            ),
            label=r.StrippedCellLineName.replace("NCI", ""),
        )
    ax.set_xscale("log")
    ax.set_ylim(-0.05, 1.43)
    ax.set_title(title, loc="left", pad=9)
    ax.set_ylabel("Signal relative to vehicle")
    ax.set_xlabel("Osimertinib (µM)" if ax is axs[1, 0] else "Osimertinib (GDSC CONC)")
    ax.grid(axis="y", color="#e6ebef")
    ax.set_xticks(
        [0.001, 0.01, 0.1, 1] + ([10] if len(x) == 8 else []),
        ["0.001", "0.01", "0.1", "1"] + (["10"] if len(x) == 8 else []),
    )
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.23),
        ncol=3,
        frameon=False,
        fontsize=7.6,
        handlelength=1.8,
        columnspacing=0.8,
    )
fig.savefig("/app/analysis/figures/lines.png", dpi=180)
fig.savefig("/tmp/lines.png", dpi=95)
