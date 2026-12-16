"""Figures for the report, all drawn from tables produced by the analysis scripts."""
import json, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

T, F = "/app/analysis/tables", "/app/analysis/figures"
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})

fig, ax = plt.subplots(1, 3, figsize=(13, 3.6), gridspec_kw={"width_ratios": [1.3, 1, 1]})
# A: pan-cancer V600E frequency
g = pd.read_csv(f"{T}/tcga_pancan_v600e_by_project.csv").sort_values("pct_V600E")
cols = ["#c0392b" if p == "TCGA-SKCM" else "#95a5a6" for p in g.project]
ax[0].barh(g.project, g.pct_V600E, color=cols)
ax[0].set_xlabel("% of patients with BRAF V600E (coordinate-based call)")
ax[0].set_title(f"TCGA, {int(g.n.sum())} patients, 33 projects", loc="left")
for i, (n, k) in enumerate(zip(g.n, g.V600E)):
    if k:
        ax[0].text(max(g.pct_V600E) * 1.01, i, f"{k}/{n}", va="center", fontsize=7)
ax[0].set_xlim(0, max(g.pct_V600E) * 1.25)

# B: DepMap gene effect by genotype (skin lines)
hdr = pd.read_csv("/app/data/raw/depmap/CRISPRGeneEffect.csv", nrows=0).columns
want = [c for c in hdr if c.split(" (")[0] in ("BRAF", "MAP2K1", "MAPK1", "RAF1")]
ge = pd.read_csv("/app/data/raw/depmap/CRISPRGeneEffect.csv", index_col=0, usecols=[hdr[0]] + want)
ge.columns = [c.split(" (")[0] for c in ge.columns]
meta = pd.read_csv(f"{T}/depmap_model_braf_class.csv", index_col=0).loc[ge.index]
skin = meta.OncotreeLineage == "Skin"
classes = ["V600E", "BRAF_WT", "BRAF_other"]
positions, data, colors = [], [], []
for j, gene in enumerate(["BRAF", "MAP2K1", "MAPK1", "RAF1"]):
    for k, c in enumerate(classes):
        v = ge.loc[skin & (meta.BRAF_class == c), gene].dropna()
        data.append(v.values); positions.append(j + (k - 1) * 0.26)
bp = ax[1].boxplot(data, positions=positions, widths=0.22, patch_artist=True, showfliers=False,
                   medianprops=dict(color="black"))
for p, c in zip(bp["boxes"], ["#c0392b", "#7f8c8d", "#2980b9"] * 4):
    p.set_facecolor(c); p.set_alpha(0.8)
for x, v in zip(positions, data):
    ax[1].scatter(np.random.default_rng(0).normal(x, 0.05, len(v)), v, s=4, color="k", alpha=0.5, zorder=3)
ax[1].axhline(-0.5, ls="--", lw=0.7, color="grey")
ax[1].set_xticks(range(4)); ax[1].set_xticklabels(["BRAF", "MAP2K1", "MAPK1", "RAF1"])
ax[1].set_ylabel("Chronos gene effect (more negative = more dependent)")
ax[1].set_title("CRISPR screens, skin lines", loc="left")
ax[1].text(0.99, 0.02, "V600E n=45 | BRAF-WT n=23 | other BRAF n=3", transform=ax[1].transAxes,
           ha="right", fontsize=7)

# C: PRISM vemurafenib AUC by genotype
auc = pd.read_csv(f"{T}/prism_auc_all_compounds.csv", index_col=0)
vem = [c for c in auc.columns if c.startswith("vemurafenib|")]
data, labels, cols2 = [], [], []
for c in vem:
    for cl, col in [("V600E", "#c0392b"), ("BRAF_other", "#2980b9"), ("BRAF_WT", "#7f8c8d")]:
        v = auc.loc[meta.BRAF_class == cl, c].dropna()
        data.append(v.values); labels.append(f"{cl}\n{c.split('|')[1][-7:]}"); cols2.append(col)
pos = np.arange(len(data)) + (np.arange(len(data)) // 3) * 0.6
bp = ax[2].boxplot(data, positions=pos, widths=0.7, patch_artist=True, showfliers=False,
                   medianprops=dict(color="black"))
for p, c in zip(bp["boxes"], cols2):
    p.set_facecolor(c); p.set_alpha(0.8)
for x, v in zip(pos, data):
    ax[2].scatter(np.random.default_rng(1).normal(x, 0.08, len(v)), v, s=4, color="k", alpha=0.5, zorder=3)
ax[2].set_xticks(pos); ax[2].set_xticklabels(labels, fontsize=6.5)
ax[2].set_ylabel("viability AUC (0-1, lower = more sensitive)")
ax[2].set_title("PRISM: vemurafenib, all lineages", loc="left")
fig.tight_layout(); fig.savefig(f"{F}/fig1_evidence_summary.png", dpi=170)
print("saved", f"{F}/fig1_evidence_summary.png")
