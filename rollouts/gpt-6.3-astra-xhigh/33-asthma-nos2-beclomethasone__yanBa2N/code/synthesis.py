from common import *
from scipy.optimize import minimize_scalar
import matplotlib.pyplot as plt
import matplotlib as mpl

mpl.rcParams.update(
    {
        "font.size": 10,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.edgecolor": "#a7b4bb",
        "axes.titlelocation": "left",
        "axes.titleweight": "bold",
        "text.color": "#142e40",
        "axes.labelcolor": "#142e40",
        "xtick.color": "#324958",
        "ytick.color": "#324958",
        "axes.axisbelow": True,
    }
)
navy = "#254d75"
teal = "#078277"
salmon = "#c75335"
gray = "#899ba9"
rng = np.random.default_rng(451)
cohorts = [
    "Air67472",
    "Bronch63142",
    "Epithelial89809",
    "RNA201955",
    "Count301357_BRUSHING",
]
labels = ["GSE67472", "GSE63142", "GSE89809", "GSE201955", "GSE301357"]
rows = []
for label, k in zip(labels, cohorts):
    a = pd.read_table(out / (k + ".tsv"))
    x = a.loc[a.case == 1, "NOS2"]
    y = a.loc[a.case == 0, "NOS2"]
    m, n = len(x), len(y)
    df = m + n - 2
    sp = np.sqrt(((m - 1) * x.var() + (n - 1) * y.var()) / df)
    g = (1 - 3 / (4 * df - 1)) * (x.mean() - y.mean()) / sp
    v = (m + n) / (m * n) + g * g / (2 * df)
    b = a[a.case == 1][["NOS2", "T2"]]
    rho = st.spearmanr(b.NOS2, b.T2)[0]
    r = b.values[rng.integers(0, m, (5000, m))]
    r = st.rankdata(r, axis=1)
    r -= r.mean(axis=1, keepdims=True)
    z = (r[:, :, 0] * r[:, :, 1]).sum(axis=1) / np.sqrt((r**2).sum(axis=1).prod(axis=1))
    lo, hi = np.quantile(z, [0.025, 0.975])
    rows.append([label, m, n, g, v, g - 1.96 * v**0.5, g + 1.96 * v**0.5, rho, lo, hi])
f = pd.DataFrame(rows, columns="id m n g v lo hi rho rlo rhi".split())
print(f.round(4).to_string(index=False))
save(f, "synthesis")


def pool(t):
    y = t.g.to_numpy()
    vi = t.v.to_numpy()
    k = len(y)
    w = 1 / vi
    q = np.sum(w * (y - np.average(y, weights=w)) ** 2)

    def criterion(tau2):
        w = 1 / (vi + tau2)
        return (
            -np.log(w).sum()
            + np.log(w.sum())
            + np.sum(w * (y - np.average(y, weights=w)) ** 2)
        )

    v = minimize_scalar(criterion, method="bounded", bounds=(0, 10)).x
    w = 1 / (vi + v)
    a = np.average(y, weights=w)
    se = np.sqrt(max(1, np.sum(w * (y - a) ** 2) / (k - 1)) / w.sum())
    b = st.t.ppf(0.975, k - 1) * se
    print(
        "REML modified HK: mean, 95%, Q,I2,tau2",
        np.round([a, a - b, a + b, q, max(0, 1 - (k - 1) / q), v], 4),
    )
    return a, b


mu, hw = pool(f)
for i in f.index:
    print("omit", f.id[i])
    pool(f.drop(i))
# Paired test against diluent and baseline, not using cells as replicates
m = pd.read_table(out / "sc_pb.tsv")
p = m[m["class"] == "epithelial"].pivot(
    index=["id", "phenotype"], columns="sample", values="cpm"
)
print("counts:", m.groupby("class")[["n", "NOS2", "positive"]].sum())
print(p.groupby("phenotype").median())
for x, y in [("Ag", "Pre"), ("Dil", "Pre"), ("Ag", "Dil")]:
    delta = (np.log2(1 + p[x]) - np.log2(1 + p[y])).dropna()
    print(
        x,
        y,
        "mean",
        delta.mean(),
        "sign test",
        st.binomtest(sum(delta > 0), len(delta)),
    )
# Compare pooled site sensitivity in donor groups and case-specific cross recruitment source prediction.
fig1, axes = plt.subplots(2, 2, figsize=(11.4, 7.6))
for j, (xx, l, h, name, col) in enumerate(
    [
        ("g", "lo", "hi", "A   Asthma versus control", navy),
        ("rho", "rlo", "rhi", "B   Within asthma: NOS2 and type-2 score", teal),
    ]
):
    ax = axes[0, j]
    ax.set_title(name, pad=12)
    ax.axvline(0, lw=1, color=gray, ls="--")
    ax.grid(axis="x", color="#ebeff0")
    yy = np.arange(5)[::-1]
    ax.errorbar(
        f[xx],
        yy,
        xerr=[f[xx] - f[l], f[h] - f[xx]],
        fmt="o",
        color=col,
        capsize=3,
        ms=6,
    )
    ax.set_yticks(
        yy,
        labels=[
            f"{i}   {m}/{n}" if not j else f"{i}   {m}"
            for i, m, n in zip(f.id, f.m, f.n)
        ],
    )
    ax.set_ylim(-0.55, 4.55)
    ax.set_xlim([(-0.8, 1.7), (-0.08, 1)][j])
    ax.set_xlabel(
        [
            "Hedges g (95% CI)   ·   cases / controls",
            "Spearman ρ (95% bootstrap interval)   ·   cases",
        ][j]
    )
ax = axes[1, 0]
ax.set_title("C   Bronchial NOS2 and exhaled NO", pad=10)
m = pd.read_table(out / "RNA201955.tsv").dropna(subset="feno")
for v, c in [("Control", gray), ("Asthma", navy)]:
    z = m[m.asthma == v]
    ax.scatter(
        z.NOS2,
        z.feno,
        label=f"{v} (n={len(z)})",
        s=23,
        alpha=0.76,
        color=c,
        edgecolors="white",
        lw=0.4,
    )
    xx = np.linspace(z.NOS2.min(), z.NOS2.max())
    ax.plot(xx, 2 ** np.polyval(np.polyfit(z.NOS2, z.logFeNO, 1), xx), color=c)
ax.set_yscale("log", base=2)
ax.set_yticks([5, 10, 20, 40, 80, 160], labels=["5", "10", "20", "40", "80", "160"])
ax.grid(axis="y", color="#ebeff0")
ax.set_ylabel("FeNO (log scale)")
ax.set_xlabel("GSE201955  ·  adjusted bronchial RNA")
ax.legend(frameon=False, fontsize=9)
ax = axes[1, 1]
ax.set_title("D   Epithelial NOS2 after airway challenge", pad=10)
ax.set_ylabel("NOS2 per million UMIs + 1 (log scale)")
ax.set_yscale("log", base=2)
ax.set_yticks([8, 32, 128, 512], labels=["8", "32", "128", "512"])
ax.grid(axis="y", color="#ebeff0")
for i, (g, c) in enumerate([("AA", navy), ("ANA", salmon)]):
    for j, (_, row) in enumerate(p.xs(g, level="phenotype").iterrows()):
        r = row[["Pre", "Dil", "Ag"]].dropna()
        x = np.array([["Pre", "Dil", "Ag"].index(s) for s in r.index]) + (
            -0.06 if not i else 0.06
        )
        ax.plot(
            x,
            1 + r.values,
            color=c,
            marker="o",
            lw=1.4,
            alpha=0.8,
            ls="-" if len(r) == 3 else ":",
            ms=5,
            label=["Allergic, asthma", "Allergic, no asthma"][i] if j == 0 else None,
        )
ax.set_ylim(6, 1500)
ax.set_xticks([0, 1, 2], ["Baseline", "Diluent", "Allergen"])
ax.set_xlabel("GSE193816  ·  one line per donor; dotted = no diluent")
ax.legend(frameon=False, fontsize=9, ncol=2, loc="upper center")
fig1.tight_layout(pad=1.6, h_pad=2.4, w_pad=2.7)
fig1.savefig(fig / "airways.png", dpi=165, bbox_inches="tight")
fig2, axes = plt.subplots(1, 2, figsize=(11.6, 4.1))
for ax, aid, title in zip(
    axes,
    [720691, 743036],
    [
        "A   Glucocorticoid reporter  ·  AID 720691",
        "B   Androgen reporter  ·  AID 743036",
    ],
):
    d = pd.read_csv(raw / f"AID{aid}.csv")
    d = d[d["readout" if aid == 720691 else "type"].str.startswith("Ratio")]
    ax.set_title(title, pad=11)
    ax.set_xscale("log")
    ax.grid(axis="y", color="#e4ebef")
    ax.axhline(0, color=gray, lw=0.8)
    ax.set_xlim(0.3, 100000)
    ax.set_ylim(-20, 150)
    ax.set_xlabel("Nominal concentration (nM)")
    ax.set_ylabel("Normalized ratio response")
    for cid, txt, c in [
        (2519, "Caffeine", gray),
        (5743, "Dexamethasone", teal),
        (21700, "Dipropionate", salmon),
        (20469, "Beclomethasone", navy),
    ]:
        t = d[d.cid == cid]
        a = t.groupby("nM").signal
        ax.plot(a.median().index, a.median(), marker="o", ms=3, lw=1.7, c=c, label=txt)
        ax.fill_between(a.min().index, a.min(), a.max(), color=c, alpha=0.11)
handles, names = axes[0].get_legend_handles_labels()
fig2.legend(handles[::-1], names[::-1], loc="lower center", frameon=False, ncol=4)
fig2.tight_layout(rect=(0, 0.10, 1, 1), pad=1.3)
fig2.savefig(fig / "reporters.png", dpi=165, bbox_inches="tight")
