from harmonize import *
import matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.spines.left": False,
        "axes.spines.bottom": False,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "axes.labelcolor": "#233b4a",
        "text.color": "#233b4a",
        "xtick.color": "#405269",
        "ytick.color": "#405269",
    }
)
x = pd.read_table(O / "ACLY.tsv").query("dist<=250000 and not pal").copy()
genes = json.load(open(R / "genes.json"))
x = x[x.pos.between(41640000, 42160000)]
fig, axs = plt.subplots(
    5, 1, figsize=(10, 8.3), height_ratios=[1, 1, 1, 1, 0.52], sharex=True
)
fig.subplots_adjust(left=0.095, right=0.975, top=0.897, bottom=0.085, hspace=0.32)
fig.text(
    0.095,
    0.955,
    "LDL-C and coronary disease peak at different positions",
    size=16,
    weight="bold",
)
fig.text(
    0.095,
    0.92,
    "Human chromosome 17  /  GRCh38   •   Shading marks the ACLY gene body",
    size=10,
)
regs = ["rs13412", "rs2304497", "rs41283425", "rs12952244"]
colors = ["#087e83", "#d57712", "#9c4d98", "#3c56a1"]
C = dict(zip(regs, colors))
for i, (a, label, t) in enumerate(
    zip(
        axs,
        [
            "LDL-C  ·  GLGC EUR",
            "CAD  ·  GCST90132314",
            "Liver ACLY RNA  ·  GTEx",
            "Coronary artery ACLY RNA  ·  GTEx",
        ],
        ["px", "pc", "QTD000266", "QTD000136"],
    )
):
    if i < 2:
        y = x.assign(p=x[t])
    else:
        e = load(t).query('gene_id=="ENSG00000131473" and type=="SNP"')
        y = x.merge(e, left_on="pos", right_on="position", suffixes=("", "_e"))
        y = y[
            ((y.alt == y.alt_e) & (y.ref == y.ref_e))
            | ((y.alt == y.ref_e) & (y.ref == y.alt_e))
        ].assign(p=lambda d: d.pvalue)
    a.axvspan(41.866916, 41.930551, color="#d9eae8", zorder=0)
    a.scatter(
        y.pos / 1e6,
        -np.log10(y.p),
        s=8,
        color="#96a8b9",
        linewidths=0,
        alpha=0.7,
        zorder=2,
    )
    a.text(0.005, 1.02, label, transform=a.transAxes, weight="bold")
    a.grid(axis="y", color="#dde4e8", linewidth=0.7)
    a.set_ylim(0, [10.6, 11.3, 4.1, 4.1][i])
    a.set_yticks([[0, 4, 8], [0, 4, 8], [0, 2, 4], [0, 2, 4]][i])
    for sn, col in C.items():
        row = y[y.rs == sn].dropna(subset=["p"])
        if row.empty:
            continue
        p = row.pos.iloc[0] / 1e6
        h = -np.log10(row.p.iloc[0])
        a.axvline(p, color=col, linewidth=0.75, alpha=0.6, linestyle=":")
        a.scatter(p, h, s=43, color=col, edgecolor="white", linewidth=0.7, zorder=5)
        if (sn in regs[:2] and i == 0) or (sn in regs[2:] and i == 1):
            a.annotate(
                sn + ("  E175D" if sn == regs[1] else ""),
                (p, h),
                xytext=(6, 2) if sn != regs[-1] else (-6, 2),
                textcoords="offset points",
                ha="left" if sn != regs[-1] else "right",
                color=col,
                size=9,
                weight="bold",
            )
    if i < 2:
        a.axhline(-np.log10(5e-8), ls="--", color="#81909b", lw=0.8)
a = axs[-1]
a.set_xlim(41.64, 42.16)
a.set_ylim(-0.2, 2.1)
a.set_yticks([])
a.set_xlabel("Position (Mb)")
fig.text(0.027, 0.49, "−log₁₀ P", rotation=90, size=11, weight="bold")
for name, h in [
    ("JUP", 0.25),
    ("P3H4", 1.32),
    ("NT5C3B", 0.25),
    ("ACLY", 1.32),
    ("ODAD4", 0.25),
    ("DNAJC7", 1.32),
    ("ZNF385C", 0.25),
    ("KAT2A", 1.32),
]:
    g = next(t for t in genes if t.get("external_name") == name)
    c = "#087e83" if name == "ACLY" else "#5f7588"
    a.plot(
        [g["start"] / 1e6, g["end"] / 1e6], [h, h], lw=4, color=c, solid_capstyle="butt"
    )
    a.text(
        (g["start"] + g["end"]) / 2e6,
        h + 0.13,
        name,
        color=c,
        fontsize=8,
        ha="center",
        va="bottom",
        weight="bold",
    )
fig.savefig(O / "region.png", dpi=185)
plt.close(fig)
