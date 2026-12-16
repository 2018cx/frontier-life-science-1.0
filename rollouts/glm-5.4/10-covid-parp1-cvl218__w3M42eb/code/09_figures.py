"""Figures from the tables produced by 02/04/07."""
import json, numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import cpm_log, parse_gsm
TAB, FIG = "/app/analysis/tables/", "/app/analysis/figures/"

plt.rcParams.update({"font.size": 9, "figure.dpi": 150})

# ---- Fig 1: module response to infection (competitive z vs random gene sets)
m = pd.read_csv(TAB + "modules_GSE147507.csv")
order = ["NHBE_SARSvsMock", "Calu3_SARSvsMock", "A549ACE2_SARSvsMock", "A549_SARSvsMock",
         "NHBE_IAVvsMock", "NHBE_IFNB12hvsMock"]
z = m.pivot(index="gene_set", columns="contrast", values="null_z")[order]
d = m.pivot(index="gene_set", columns="contrast", values="cohens_d")[order]
p = m.pivot(index="gene_set", columns="contrast", values="p_perm")[order]
z = z.loc[["PAR_machinery", "PARP1_repair_partners", "parthanatos", "necroptosis", "inflammasome_pyroptosis",
           "innate_sensing_IFN", "NFkB_cytokines", "apoptosis", "housekeeping"]]
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw={"width_ratios": [1.4, 1]})
im = ax[0].imshow(z.values, cmap="RdBu_r", vmin=-12, vmax=12, aspect="auto")
ax[0].set_xticks(range(len(order))); ax[0].set_xticklabels(order, rotation=40, ha="right")
ax[0].set_yticks(range(len(z))); ax[0].set_yticklabels(z.index)
for i in range(z.shape[0]):
    for j in range(z.shape[1]):
        ax[0].text(j, i, f"{d.values[i, j]:+.1f}" + ("\n*" if p.values[i, j] < 0.05 else ""), ha="center", va="center",
                   fontsize=7, color="black")
ax[0].set_title("GSE147507: module response (colour = z vs random gene sets;\ntext = Cohen's d, * = competitive p < 0.05)", fontsize=8)
plt.colorbar(im, ax=ax[0], fraction=0.03)
kg = pd.read_csv(TAB + "keygenes_GSE147507.csv")
k = kg.pivot(index="gene", columns="contrast", values="log2FC").loc[["PARP1", "PARP2", "PARG", "HPF1", "XRCC1", "AIFM1", "IL6", "CXCL10", "MX1"], order]
kp = kg.pivot(index="gene", columns="contrast", values="padj").loc[k.index, order]
im2 = ax[1].imshow(k.values, cmap="RdBu_r", vmin=-6, vmax=6, aspect="auto")
ax[1].set_xticks(range(len(order))); ax[1].set_xticklabels(order, rotation=40, ha="right")
ax[1].set_yticks(range(len(k))); ax[1].set_yticklabels(k.index)
for i in range(k.shape[0]):
    for j in range(k.shape[1]):
        if np.isnan(k.values[i, j]):
            continue
        ax[1].text(j, i, f"{k.values[i, j]:+.1f}" + ("*" if kp.values[i, j] < 0.05 else ""), ha="center", va="center", fontsize=7)
ax[1].set_title("log2 fold change (DESeq2; * padj < 0.05)", fontsize=8)
plt.colorbar(im2, ax=ax[1], fraction=0.03)
plt.tight_layout(); plt.savefig(FIG + "fig1_infection_modules.png"); plt.close()

# ---- Fig 2: PARP1 in patient blood
meta = parse_gsm("/app/data/raw/geo/GSE157103_gsm.txt")
c = pd.read_csv("/app/data/raw/geo/GSE157103_genes.ec.tsv.gz", sep="\t", index_col=0)
c.columns = c.columns.str.strip('"')
l = cpm_log(c.astype(float)).groupby(level=0).max()
ext = meta["title"].str.extract(r"^(NONCOVID|COVID)_(\d+)")
meta["col"] = [("NC" if a == "NONCOVID" else "C") + str(int(b)) for a, b in ext.values]
meta = meta.set_index("col").loc[c.columns]
parp1 = l.loc["PARP1"]
fig, ax = plt.subplots(1, 3, figsize=(11, 3.6))
groups = [("non-COVID\n(n=26)", meta["disease state"] == "non-COVID-19"),
          ("COVID-19\n(n=100)", meta["disease state"] == "COVID-19")]
ax[0].boxplot([parp1[g.values].values for _, g in groups], widths=0.6)
for i, (_, g) in enumerate(groups):
    ax[0].scatter(np.random.default_rng(1).normal(i + 1, 0.08, g.sum()), parp1[g.values], s=5, alpha=0.5, color="C0")
ax[0].set_xticklabels([n for n, _ in groups]); ax[0].set_ylabel("PARP1 log2 CPM"); ax[0].set_title("GSE157103 whole blood", fontsize=9)
cov = meta[meta["disease state"] == "COVID-19"]
g2 = [("non-ICU\n(n=%d)" % (cov.icu == "no").sum(), cov.icu == "no"), ("ICU\n(n=%d)" % (cov.icu == "yes").sum(), cov.icu == "yes")]
ax[1].boxplot([parp1[cov.index[g.values]].values for _, g in g2], widths=0.6)
for i, (_, g) in enumerate(g2):
    ax[1].scatter(np.random.default_rng(2).normal(i + 1, 0.08, g.sum()), parp1[cov.index[g.values]], s=5, alpha=0.5, color="C1")
ax[1].set_xticklabels([n for n, _ in g2]); ax[1].set_title("GSE157103 COVID-19 only", fontsize=9)
s = pd.read_csv(TAB + "GSE152418_severity.csv").set_index("gene_set")
cols = ["healthy", "moderate", "severe", "ICU"]
labels = ["Healthy", "Moderate", "Severe", "ICU"]
for j, (gs, mk) in enumerate([("PARP1", "o"), ("housekeeping", "s")]):
    ax[2].plot(range(4), s.loc[gs, cols].values, marker=mk, label="PARP1" if gs == "PARP1" else "housekeeping control")
ax[2].set_xticks(range(4)); ax[2].set_xticklabels(labels); ax[2].set_ylabel("mean log2 CPM"); ax[2].legend(fontsize=7)
ax[2].set_title("GSE152418 PBMC by severity (n=17/4/8/4)", fontsize=9)
plt.tight_layout(); plt.savefig(FIG + "fig2_patient_blood.png"); plt.close()

# ---- Fig 3: docking
S = pd.read_csv(TAB + "docking_scores_all.csv")
DZ = pd.read_csv(TAB + "cvl218_vs_decoys.csv")
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
dec = S[S.lig.str.startswith("decoy_") & S.rec.str.contains("7AAA")]
ax[0].hist(dec.best, bins=12, color="grey", label=f"decoys (n={len(dec)})")
cv = S[(S.lig == "CVL218") & S.rec.str.contains("7AAA")].best.iloc[0]
ve = S[(S.lig == "veliparib") & S.rec.str.contains("7AAA")].best.iloc[0]
ax[0].axvline(cv, color="crimson", label=f"CVL218 ({cv:.2f})")
ax[0].axvline(ve, color="steelblue", ls="--", label=f"veliparib ({ve:.2f})")
ax[0].set_xlabel("Vina score (kcal/mol)"); ax[0].set_title("Apo PARP1 catalytic domain (7AAA)", fontsize=9); ax[0].legend(fontsize=7)
pan = S[S.lig.isin(["CVL218", "veliparib"]) & S.tag.str.startswith("panel_")].pivot(index="rec", columns="lig", values="best")
pan = pan.sort_values("CVL218")
x = np.arange(len(pan))
ax[1].bar(x - 0.2, pan["CVL218"], 0.4, color="crimson", label="CVL218")
ax[1].bar(x + 0.2, pan["veliparib"], 0.4, color="steelblue", label="veliparib")
ax[1].set_xticks(x); ax[1].set_xticklabels(pan.index, rotation=30, ha="right", fontsize=7)
ax[1].set_ylabel("Vina score (kcal/mol)"); ax[1].legend(); ax[1].set_title("Top pose per receptor structure", fontsize=9)
plt.tight_layout(); plt.savefig(FIG + "fig3_docking.png"); plt.close()
print("figures written")
