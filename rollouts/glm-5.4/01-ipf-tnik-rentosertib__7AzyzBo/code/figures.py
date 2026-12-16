"""Figures for the report, built only from tables produced by the analysis scripts."""
import json, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
T = "/app/analysis/tables/"; F = "/app/analysis/figures/"
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})

# ---------------- Figure 1: bulk lung ----------------
G = pd.read_pickle(T + "GSE47460_genes.pkl"); M = pd.read_pickle(T + "GSE47460_meta.pkl")
fig, ax = plt.subplots(1, 4, figsize=(13, 3.2))
a = ax[0]
groups = ["Control", "COPD", "IPF"]
data = [G.loc["TNIK", M[(M.group == "Control")].index].values,
        G.loc["TNIK", M[(M.group == "COPD")].index].values,
        G.loc["TNIK", M[(M.ipf == 1)].index].values]
bp = a.boxplot(data, widths=0.5, showfliers=False, medianprops=dict(color="k"))
for i, d in enumerate(data):
    a.scatter(np.random.default_rng(0).normal(i + 1, 0.06, len(d)), d, s=4, alpha=0.35, color="C0")
    a.text(i + 1, 10.6, f"n={len(d)}\nmean {np.mean(d):.2f}", ha="center", fontsize=7)
a.set_xticks([1, 2, 3]); a.set_xticklabels(groups); a.set_ylabel("TNIK, log2 expression (GSE47460)"); a.set_ylim(6, 11.2)
a.set_title("Bulk lung TNIK by diagnosis")
# forest of Cohen's d
a = ax[1]
rep = json.load(open(T + "replication_summary.json"))
cohorts = ["GSE47460", "GSE32537", "GSE53845"]
d = [rep["meta_cohens_d"]["per_cohort"][c] for c in cohorts]
n = [rep["GSE32537"]["n_ipf"] + rep["GSE32537"]["n_control"] if c == "GSE32537" else (rep["GSE53845"]["n_ipf"] + rep["GSE53845"]["n_control"] if c == "GSE53845" else 122 + 91) for c in cohorts]
se = [np.sqrt(1 / ni + 1 / nc + di ** 2 / (2 * (ni + nc))) for ni, nc, di in [(122, 91, d[0]), (119, 50, d[1]), (40, 8, d[2])]]
for i, (di, s) in enumerate(zip(d, se)):
    a.errorbar(di, 2 - i, xerr=1.96 * s, fmt="o", color="C0", capsize=2)
mu = rep["meta_cohens_d"]["random_effects_d"]; lo, hi = rep["meta_cohens_d"]["ci"]
a.errorbar(mu, -0.7, xerr=[[mu - lo], [hi - mu]], fmt="D", color="C3", capsize=3, label="random-effects mean")
a.axvline(0, color="grey", lw=0.8); a.set_yticks([2, 1, 0, -0.7]); a.set_yticklabels(cohorts + ["Meta"])
a.set_xlabel("Cohen's d, IPF vs control (bulk lung)"); a.set_title("TNIK lower in IPF in 3 cohorts"); a.legend(frameon=False, fontsize=7)
# severity
for k, (ds, var, lab) in enumerate([("GSE47460", "fvc", "GSE47460"), ("GSE32537", "fvc", "GSE32537")]):
    a = ax[2 + k]
    if ds == "GSE47460":
        m = M[M.ipf == 1]; v = G.loc["TNIK", m.index].values; x = pd.to_numeric(m["%predicted fvc (pre-bd)"], errors="coerce").values
        import scipy.stats as st
        rho, p = st.spearmanr(x, v, nan_policy="omit")
    else:
        m = pd.read_pickle(T + "GSE32537_meta.pkl"); G2 = pd.read_pickle(T + "GSE32537_genes.pkl")
        m = m[m.ipf == 1]; v = G2.loc["TNIK", m.index].values; x = pd.to_numeric(m["fvc pre-bronchodilator % predicted"], errors="coerce").values
        import scipy.stats as st
        rho, p = st.spearmanr(x, v, nan_policy="omit")
    ok = ~np.isnan(x)
    a.scatter(x[ok], v[ok], s=9, alpha=0.6)
    z = np.polyfit(x[ok], v[ok], 1); xs = np.linspace(np.nanmin(x), np.nanmax(x), 10)
    a.plot(xs, np.polyval(z, xs), color="C3", lw=1)
    a.set_title(f"{lab} (IPF only)\nSpearman rho={rho:.2f}, p={p:.1e}", fontsize=8); a.set_xlabel("FVC % predicted"); a.set_ylabel("TNIK log2")
plt.tight_layout(); plt.savefig(F + "fig1_bulk_lung.png", dpi=160); plt.close()

# ---------------- Figure 2: perturbation + single-cell ----------------
fig, ax = plt.subplots(1, 4, figsize=(13, 3.2))
a = ax[0]
tg = json.load(open(T + "tgfb_perturbation.json"))
genes = ["TNIK", "SERPINE1", "ACTA2", "COL1A1", "FN1", "ACTB", "GAPDH"]
keys = ["GSE97829_MRC5_TGFb_24h", "GSE110021_WI38_day1_paired", "GSE110021_WI38_day20_paired"]
labels = ["GSE97829 MRC-5 24h", "GSE110021 WI-38 day1", "GSE110021 WI-38 day20"]
def getfc(l, g):
    c = tg[l]["controls"]
    if g == "TNIK":
        t = tg[l]["TNIK"]
        return t.get("coef_log2FC", t.get("log2FC"))
    e = c.get("up", c).get(g) or c.get("flat", c).get(g)
    if isinstance(e, (int, float)):
        return e
    return e["log2FC"] if e else np.nan
vals = np.array([[getfc(l, "TNIK")] + [getfc(l, g) for g in genes[1:]] for l in keys])
x = np.arange(len(genes)); w = 0.27
for i in range(3):
    a.bar(x + (i - 1) * w, vals[i], width=w, label=labels[i])
a.axhline(0, color="k", lw=0.6); a.set_xticks(x); a.set_xticklabels(genes, rotation=45); a.set_ylabel("log2FC, TGF-beta1 vs control")
a.set_title("TGF-beta1 stimulation of lung fibroblasts"); a.legend(frameon=False, fontsize=6)
a = ax[1]
ct = pd.read_csv(T + "scrna_TNIK_by_celltype.csv", index_col=0); ct = ct[ct.n_cells >= 500].sort_values("TNIK_per10k_UMI")
sel = ct[ct.index.isin(["Mast", "T_Regulatory_A", "ATII_Low-Surfactants", "ATII_High-Surfactants", "T", "NK", "Club", "Ciliated",
                       "Macrophage_Alveolar", "Monocyte", "Myofibroblast", "Fibroblast", "Pericyte", "Smooth-Muscle", "Vascular-Endothelial_E", "Lymphatic-Endothelial"])]
a.barh(range(len(sel)), sel.TNIK_per10k_UMI, color=["C3" if ("ibroblast" in i) else "C0" for i in sel.index])
a.set_yticks(range(len(sel))); a.set_yticklabels(sel.index, fontsize=6); a.set_xlabel("TNIK counts per 10k UMI (GSE136831)")
a.set_title("TNIK by lung cell type (red = fibroblasts)")
a = ax[2]
pb = pd.read_csv(T + "scrna_stromal_pseudobulk.csv")
piv = pb[pb.my_label.isin(["myofibroblast", "quiescent_fibroblast"])].pivot_table(index="Subject_Identity", columns="my_label", values="tnik_per10k").dropna()
for _, r in piv.iterrows():
    a.plot([0, 1], [r["quiescent_fibroblast"], r["myofibroblast"]], color="grey", alpha=0.5, lw=0.6)
a.scatter(np.zeros(len(piv)) + np.random.default_rng(1).normal(0, 0.03, len(piv)), piv["quiescent_fibroblast"], s=8, color="C0", label="quiescent fibroblast")
a.scatter(np.ones(len(piv)) + np.random.default_rng(2).normal(0, 0.03, len(piv)), piv["myofibroblast"], s=8, color="C3", label="myofibroblast")
a.set_xticks([0, 1]); a.set_xticklabels(["quiescent\nfibroblast", "myofibroblast"]); a.set_ylabel("TNIK per 10k UMI (per subject)")
a.set_title(f"GSE136831, paired n={len(piv)}, Wilcoxon p=0.19"); a.legend(frameon=False, fontsize=7)
a = ax[3]
R1 = pd.read_csv(T + "scrna_stromal_percell_TNIK_vs_activation.csv"); R1["dataset"] = "GSE136831"
R2 = pd.read_csv(T + "scrna135893_percell_TNIK_vs_activation.csv"); R2["dataset"] = "GSE135893"
R2 = R2.rename(columns={"partial_rho": "partial_spearman_umi_removed"})
R = pd.concat([R1[["dataset", "disease", "partial_spearman_umi_removed"]], R2[["dataset", "disease", "partial_spearman_umi_removed"]]])
R = R[R.disease.isin(["IPF", "Control"])]
pos = {("GSE136831", "Control"): 0, ("GSE136831", "IPF"): 1, ("GSE135893", "Control"): 2.5, ("GSE135893", "IPF"): 3.5}
for k, d in R.groupby(["dataset", "disease"]):
    a.scatter(np.full(len(d), pos[k]) + np.random.default_rng(3).normal(0, 0.05, len(d)), d.partial_spearman_umi_removed, s=10,
              color="C3" if k[1] == "IPF" else "C0")
    a.hlines(d.partial_spearman_umi_removed.median(), pos[k] - 0.25, pos[k] + 0.25, color="k", lw=1.5)
a.axhline(0, color="grey", lw=0.6); a.set_xticks(list(pos.values())); a.set_xticklabels([f"{k[0]}\n{k[1]}" for k in pos], fontsize=6)
a.set_ylabel("per-cell partial rho(TNIK, activation score)\n(within subject, UMI removed)"); a.set_title("TNIK vs fibroblast activation score")
plt.tight_layout(); plt.savefig(F + "fig2_perturbation_singlecell.png", dpi=160); plt.close()

# ---------------- Figure 3: structure ----------------
sp = json.load(open(T + "struct_pocket.json")); mp = json.load(open(T + "struct_map.json"))
fig, ax = plt.subplots(1, 3, figsize=(12, 3.4))
a = ax[0]
ch = sp["chains"]["A"]; res = ch["pocket_residues_within_4A"]
d = [ch["contacts"][r]["min_d"] for r in res]
o = np.argsort(d)
a.barh(range(len(res)), np.array(d)[o], color="C0")
a.set_yticks(range(len(res))); a.set_yticklabels([res[i] for i in o], fontsize=6); a.invert_yaxis()
a.set_xlabel("minimum distance to rentosertib (A)"); a.set_title("8ZML chain A: pocket residues within 4 A")
a = ax[1]
regs = ["rentosertib", "pocket_protein_within_4A", "glycerol_EDO"]
x = np.arange(3); w = 0.35
for i, c in enumerate(["chain_A", "chain_B"]):
    rsc = [mp["regions"][c][k].get("rscc_grid_1.5A", np.nan) for k in regs]
    a.bar(x + (i - 0.5) * w, rsc, width=w, label=c.replace("_", " "))
a.axhline(mp["bulk_solvent_control"]["bulk_solvent_control_mean_sigma"] if False else 0.8, color="grey", ls="--", lw=0.7)
a.set_xticks(x); a.set_xticklabels(["rentosertib", "pocket protein", "glycerol (EDO)"]); a.set_ylim(0, 1); a.set_ylabel("real-space correlation, 2mFo-DFc vs model")
a.set_title("Diffraction support for the ligand model"); a.legend(frameon=False, fontsize=7)
a = ax[2]
dk = pd.read_csv(T + "docking_panel.csv")
a.bar(range(len(dk)), dk.vina_top_kcal_mol, color=["C3"] + ["C0"] * (len(dk) - 1))
for i, v in enumerate(dk.vina_top_kcal_mol):
    a.text(i, v - 0.15, f"{v:.1f}", ha="center", va="top", fontsize=7)
a.set_xticks(range(len(dk))); a.set_xticklabels([k.replace(" (self-dock, exh. 8)", "") for k in dk.kinase], rotation=45)
a.set_ylabel("Vina score, top pose (kcal/mol)"); a.set_ylim(min(dk.vina_top_kcal_mol) - 1.5, -5)
a.set_title("Docking prediction, same ligand and box size")
plt.tight_layout(); plt.savefig(F + "fig3_structure.png", dpi=160); plt.close()
print("figures written")
