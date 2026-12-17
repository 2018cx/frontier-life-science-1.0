import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd, numpy as np
from fetch import D, A

T = A / "tables"
F = A / "figures"
rng = np.random.default_rng(2)
plt.rcParams.update(
    {
        "axes.spines.top": False,
        "axes.spines.right": False,
        "font.size": 10,
        "axes.edgecolor": "#9babb9",
        "axes.labelcolor": "#294558",
        "text.color": "#162f41",
        "xtick.color": "#294558",
        "ytick.color": "#294558",
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.titlepad": 12,
        "axes.titlesize": 12,
        "figure.dpi": 130,
    }
)
cols = ["#087670", "#ad5221"]
labels = ["V600E", "No BRAF call"]
ko = pd.read_csv(T / "braf_cn.csv", index_col=0)
model = pd.read_csv(D / "Model.csv", index_col="ModelID")
ko = ko[model.loc[ko.index].EngineeredModel.isna()]
pr = pd.read_csv(T / "prism_doses.csv")
pr = pr[(pr.drug == "vemurafenib") & (pr.screen == "MTS010")].merge(
    pd.read_csv(T / "models.csv"), on="ModelID"
)
pr = pr[pr.mel]
pr = (
    pr.groupby(["genotype", "PatientID"])[[str(i) for i in range(1, 9)]]
    .mean()
    .reset_index()
)
fig, axs = plt.subplots(2, 2, figsize=(11, 7.6), layout="constrained")
ax = axs[0, 0]
genes = ["BRAF", "MAP2K1", "MAPK1", "NRAS", "RAF1", "RHEB"]
ax.axhline(0, color="#9babb9", lw=0.85)
for j, gt in enumerate(["E", "WT"]):
    z = ko[ko.genotype == gt]
    for i, g in enumerate(genes):
        y = z[g].values
        pt = i + (j - 0.5) * 0.34
        ax.scatter(
            pt + rng.uniform(-0.105, 0.105, len(y)),
            y,
            c=cols[j],
            s=11,
            alpha=0.55,
            edgecolors="none",
        )
        ax.plot(
            [pt - 0.12, pt + 0.12],
            [y.mean()] * 2,
            color=cols[j],
            lw=2.3,
            label=f"{labels[j]} ({len(y)})" if i == 0 else None,
        )
ax.set_xticks(range(len(genes)), genes)
ax.set_ylabel("Guide depletion, log₂ vs plasmid")
ax.legend(frameon=False, loc="lower right", ncol=2, fontsize=9)
ax.set_ylim(-6.3, 1.75)
ax.set_title("A   Genetic perturbation · melanoma lines")
ax = axs[0, 1]
ax.axhline(0, color="#9babb9", lw=0.85)
for j, gt in enumerate(["E", "WT"]):
    y = pr[pr.genotype == gt].iloc[:, 2:].to_numpy()
    x = np.arange(8)
    b = rng.choice(y, size=(3000, len(y)), replace=True, axis=0).mean(axis=1)
    ax.fill_between(
        x, *np.quantile(b, [0.025, 0.975], axis=0), color=cols[j], alpha=0.14, lw=0
    )
    ax.plot(
        x,
        y.mean(axis=0),
        "o-",
        ms=4,
        color=cols[j],
        lw=2,
        label=f"{labels[j]} ({len(y)})",
    )
ax.set_xticks(
    np.arange(8),
    ["0.00061", "0.0024", "0.0098", "0.039", "0.16", "0.625", "2.5", "10"],
    fontsize=8,
)
ax.set_xlabel("Vemurafenib (µM)")
ax.set_ylabel("PRISM signal, log₂ vs vehicle")
ax.set_title("B   Vemurafenib · melanoma lines")
ax.legend(frameon=False, loc="lower left", fontsize=9)
ax = axs[1, 0]
p = pd.read_csv(T / "protein_lfc.csv").query(
    'genotype=="E" and Compound=="Vemurafenib"'
)
p = p[p["Time Point"] == 1]
ax.axhline(0, color="#9babb9", lw=0.85)
for c, col in zip(
    ["pERK", "pMEK", "pAKT", "pH3"], ["#087670", "#4359a2", "#ad5221", "#897785"]
):
    v = p.groupby("Drug Concentration")[c]
    x = np.arange(7)
    ax.plot(x, v.median(), "o-", ms=4, lw=1.9, color=col, label=c)
    ax.fill_between(x, v.quantile(0.25), v.quantile(0.75), color=col, alpha=0.09, lw=0)
ax.legend(ncol=2, loc="lower left", frameon=False, fontsize=9)
ax.set_xticks(x, [str(s) for s in sorted(p["Drug Concentration"].unique())], fontsize=8)
ax.set_xlabel("Vemurafenib (µM)")
ax.set_ylabel("Phosphosignal, log₂ vs vehicle")
ax.set_title("C   Protein response at 1 h · V600E lines")
ax = axs[1, 1]
c = pd.read_csv(T / "cellcounts.csv").query('genotype=="E"')
c = c[c["Drug Concentration"] == 1]
t = c.pivot(index="Cell line", columns="Time Point", values="log2_nuclei")
ax.axhline(0, color="#9babb9", lw=0.85)
for k, y in t.iterrows():
    ax.plot(
        t.columns,
        y,
        "o-",
        lw=1.1,
        ms=4,
        color="#ad5221" if k == "LOXIMVI" else "#087670",
        alpha=0.7,
    )
ax.set_xticks(t.columns)
ax.set_xlabel("Treatment time (h)")
ax.set_ylabel("Nucleus count, log₂ vs vehicle")
ax.set_title("D   Cell accumulation at 1 µM · V600E lines")
ax.text(71, 0.7, "LOXIMVI", color="#ad5221", ha="right", fontsize=9)
fig.savefig(F / "mechanism.png", dpi=180, bbox_inches="tight")
plt.close(fig)
