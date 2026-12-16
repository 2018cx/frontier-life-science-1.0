import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
plt.rcParams.update({"font.size": 9, "figure.dpi": 150})
T = "/app/analysis/tables/"; F = "/app/analysis/figures/"
def ci(beta, t, n):
    se = np.abs(beta / t) if t != 0 else np.nan
    crit = stats.t.ppf(0.975, max(n - 5, 1)); return beta - crit * se, beta + crit * se

# Fig 1: MAPT mRNA effect sizes across datasets
rows = []
a = pd.read_csv(T + "GSE122063_VaD_AD_vs_control.csv"); a = a[a.gene == "MAPT"]
for _, r in a.iterrows(): rows.append(("GSE122063 bulk cortex: %s\n(%s vs control)" % (r.region, r.contrast.replace("_vs_", " vs ")), r.beta, *ci(r.beta, r.t, r.n), r.p))
b = pd.read_csv(T + "GSE5281_AD_vs_normal_by_region.csv"); b = b[b.gene == "MAPT"]
for _, r in b.iterrows(): rows.append(("GSE5281 microdissected neurons: %s\n(AD vs normal)" % r.region, r.beta_AD, *ci(r.beta_AD, r.t, int(r.n_AD + r.n_ctrl)), r.p))
d = pd.read_csv(T + "GSE104687_braak_dementia_effects.csv"); d = d[(d.gene == "MAPT") & (d.model == "dementia")]
names = {"FWM": "frontal white matter", "HIP": "hippocampus", "PCx": "parietal cortex", "TCx": "temporal cortex"}
for _, r in d.iterrows(): rows.append(("GSE104687 bulk: %s\n(dementia vs none)" % names[r.region], r.beta, *ci(r.beta, r.t, int(r.n)), r.p))
fig, ax = plt.subplots(figsize=(6.5, 0.3 * len(rows) + 1))
y = np.arange(len(rows))[::-1]
for yy, (lab, be, lo, hi, p) in zip(y, rows):
    ax.errorbar(be, yy, xerr=[[be - lo], [hi - be]], fmt="o", color="#b2182b" if p < 0.05 else "#4d4d4d", capsize=2)
ax.axvline(0, color="k", lw=0.8); ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=7)
ax.set_xlabel("MAPT mRNA effect (standardized beta, 95% CI); red = p<0.05")
plt.tight_layout(); plt.savefig(F + "fig1_MAPT_AD_effects_across_datasets.png"); plt.close()

# Fig 2: GSE104687 Braak-stage slopes for MAPT vs pathology-responsive and neuronal genes
r = pd.read_csv(T + "GSE104687_braak_dementia_effects.csv"); r = r[r.model.isna()]
genes = ["MAPT", "TREM2", "CD68", "CSF1R", "GFAP", "APOE", "APP", "SYT1", "RBFOX3", "SLC17A7"]
regs = ["PCx", "TCx", "HIP", "FWM"]
fig, axes = plt.subplots(1, 4, figsize=(9, 2.8), sharey=True)
for ax, reg in zip(axes, regs):
    sub = r[r.region == reg].set_index("gene").reindex(genes)
    se = (sub.beta_braak / sub.t).abs()
    ax.barh(np.arange(len(genes))[::-1], sub.beta_braak, xerr=1.96 * se, color=["#b2182b" if g == "MAPT" else "#888888" for g in genes], capsize=2)
    ax.set_title(reg, fontsize=9); ax.axvline(0, color="k", lw=0.7)
axes[0].set_yticks(np.arange(len(genes))[::-1]); axes[0].set_yticklabels(genes)
fig.text(0.5, 0.01, "standardized mRNA change per Braak stage (95% CI, donor-clustered)", ha="center")
plt.tight_layout(rect=(0, 0.04, 1, 1)); plt.savefig(F + "fig2_GSE104687_braak_slopes.png"); plt.close()

# Fig 3: sildenafil dose-response heatmap (GSE254742)
h = pd.read_csv(T + "GSE254742_sildenafil_dose_response_selected_genes.csv", index_col=0)
order = ["MAPT", "SYT1", "RBFOX3", "NEFL", "STMN2", "SLC17A7", "MAP2", "TUBB3", "PDE5A", "PDE3A", "PRKG1", "GUCY1A2", "FYN", "MARK4", "CDK5R1", "MARK1", "GSK3B",
         "HMOX1", "DDIT3", "ATF3", "SQSTM1", "CDKN1A", "BAX", "CTSD", "LAMP1"]
order = [g for g in order if g in h.index]
m = h.loc[order, [c for c in h.columns if c.startswith("fc_")]]
fig, ax = plt.subplots(figsize=(4.5, 6)); im = ax.imshow(m.values, cmap="RdBu_r", vmin=-1.5, vmax=1.5, aspect="auto")
ax.set_xticks(range(m.shape[1])); ax.set_xticklabels([c.replace("fc_", "") + " uM" for c in m.columns], rotation=45)
ax.set_yticks(range(len(order))); ax.set_yticklabels(order, fontsize=7); plt.colorbar(im, label="log2FC vs DMSO")
ax.set_title("GSE254742: sildenafil in AD iPSC-neurons\n(single line, n=2 wells/dose)", fontsize=9)
plt.tight_layout(); plt.savefig(F + "fig3_GSE254742_sildenafil_dose_response.png"); plt.close()

# Fig 4: snRNA-seq cell-type expression of MAPT and PDE genes
s = pd.read_csv(T + "snrna_GSE138852_celltype_expression.csv")
p = s.pivot(index="gene", columns="celltype", values="frac_expressing")
genes = ["MAPT", "SYT1", "PDE5A", "PDE4B", "PDE4D", "PRKG1", "PDE1B"]; cols = ["neuron", "astro", "OPC", "oligo", "mg", "endo"]
p = p.loc[genes, cols]
fig, ax = plt.subplots(figsize=(5, 3)); im = ax.imshow(p.values, cmap="viridis", vmin=0, vmax=1, aspect="auto")
ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols); ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes)
for i in range(len(genes)):
    for j in range(len(cols)): ax.text(j, i, "%.2f" % p.values[i, j], ha="center", va="center", color="w", fontsize=7)
plt.colorbar(im, label="fraction of nuclei detecting transcript")
ax.set_title("GSE138852 entorhinal cortex snRNA-seq (13,214 nuclei)", fontsize=9)
plt.tight_layout(); plt.savefig(F + "fig4_snrna_celltype_expression.png"); plt.close()
print("figures written")
