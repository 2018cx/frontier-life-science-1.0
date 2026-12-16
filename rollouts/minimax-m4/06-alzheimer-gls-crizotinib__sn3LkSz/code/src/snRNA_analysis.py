"""Single-nucleus analysis of GLS in GSE138852 (entorhinal cortex, 12 individuals, 13,214 nuclei).
Outputs tables to /app/analysis/tables."""
import pandas as pd, numpy as np
from scipy import stats
import itertools, json, sys

OUT = "/app/analysis/tables/"
X = pd.read_pickle(OUT + "GSE138852_counts.pkl")          # genes x cells (raw counts)
cov = pd.read_csv("/app/data/raw/GSE138852_covariates.csv.gz", index_col=0)
cov["batch"] = [c.split("_", 1)[1] for c in cov.index]
cov = cov.rename(columns={"oupSample.batchCond": "cond", "oupSample.cellType": "celltype",
                          "oupSample.subclustID": "subclust"})
assert (X.columns == cov.index).all()

# normalisation: counts-per-10k + log1p
lib = X.sum(axis=0)
norm = X.div(lib, axis=1) * 1e4
log = np.log1p(norm)
log.to_pickle(OUT + "GSE138852_log1p_cp10k.pkl")

genes = ["GLS", "GLS2", "GFAP", "AQP4", "S100B", "ALDH1L1", "GJA1", "SLC1A2", "SLC1A3", "GLUL",
         "VIM", "SERPINA3", "C3", "IFITM3", "CLU", "CST3", "APOE", "FABP7", "MAOB", "AQP1",
         "GRIN1", "GRIN2A", "GRIN2B", "GRIN2C", "GRIN2D", "GRIA1", "GRIA2", "GRIA3", "GRIA4",
         "GRM1", "GRM5", "SLC17A7", "SLC17A6", "RBFOX3", "SNAP25", "CAMK2A", "CAMK2B", "CACNA1A",
         "NOS1", "PTEN", "DLG4", "HOMER1", "SLC1A1", "GAD1", "GAD2", "TREM2", "MBP", "PDGFRB", "CLDN5"]
present = [g for g in genes if g in log.index]
missing = [g for g in genes if g not in log.index]
print("missing genes:", missing)

res = {}
# ---------- 1. GLS by cell type ----------
ct = cov["celltype"]
rows = []
for c in sorted(ct.unique()):
    idx = ct[ct == c].index
    sub = log.loc["GLS", idx]
    rows.append(dict(celltype=c, n_cells=len(idx), mean_log1p=sub.mean(), pct_expr=(sub > 0).mean() * 100,
                     mean_counts=X.loc["GLS", idx].mean()))
df_ct = pd.DataFrame(rows).sort_values("mean_log1p", ascending=False)
df_ct.to_csv(OUT + "snRNA_GLS_by_celltype.csv", index=False)
print(df_ct.to_string(index=False))

# ---------- 2. astrocyte analysis ----------
astro = cov[ct == "astro"]
alog = log[astro.index]
print("\nastrocytes:", alog.shape)

# reactivity markers
react = [g for g in ["GFAP", "AQP4", "S100B", "VIM", "SERPINA3", "C3", "IFITM3", "CLU", "CST3", "APOE", "GJA1", "ALDH1L1", "FABP7", "MAOB"] if g in log.index]
astro_mark = [g for g in ["SLC1A2", "SLC1A3", "GLUL"] if g in log.index]
exc = [g for g in ["GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "GRIA3", "GRIA4", "GRM5", "CAMK2A", "CAMK2B", "CACNA1A", "NOS1", "PTEN", "DLG4", "HOMER1"] if g in log.index]

def corr_table(sub_log, target="GLS", gene_list=react + astro_mark + exc, min_expr=0.05):
    out = []
    y = sub_log.loc[target]
    for g in gene_list:
        x = sub_log.loc[g]
        if (x > 0).mean() < min_expr:
            out.append(dict(gene=g, pct_expr=(x > 0).mean() * 100, spearman_r=np.nan, p=np.nan, n=len(x)))
            continue
        r, p = stats.spearmanr(x, y)
        out.append(dict(gene=g, pct_expr=(x > 0).mean() * 100, spearman_r=r, p=p, n=len(x)))
    return pd.DataFrame(out)

# 2a. single-cell correlations within astrocytes
df_a_corr = corr_table(alog)
df_a_corr["q_bh"] = _bh(df_a_corr["p"]) if False else np.nan
def bh(p):
    p = np.asarray(p, dtype=float); n = len(p); o = np.argsort(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / (np.arange(n) + 1))[::-1])[::-1]
    return np.clip(q, 0, 1)
df_a_corr["q_bh"] = bh(df_a_corr["p"].fillna(1.0).values)
df_a_corr.to_csv(OUT + "snRNA_astro_GLS_singlecell_correlations.csv", index=False)
print("\nastrocyte single-cell Spearman with GLS:")
print(df_a_corr.sort_values("spearman_r", ascending=False).to_string(index=False))

# 2b. within-batch correlations (control for batch/library effects)
rows = []
for b, idx in astro.groupby("batch").groups.items():
    sub = alog[idx]
    for g in react + astro_mark:
        if (sub.loc[g] > 0).mean() < 0.05:
            continue
        r, p = stats.spearmanr(sub.loc[g], sub.loc["GLS"])
        rows.append(dict(batch=b, cond=astro.loc[idx[0], "cond"], gene=g, r=r, p=p, n=len(idx)))
df_ab = pd.DataFrame(rows)
df_ab.to_csv(OUT + "snRNA_astro_GLS_within_batch_correlations.csv", index=False)
agg = df_ab.groupby("gene").agg(mean_r=("r", "mean"), sd_r=("r", "std"), n_batches=("r", "size")).reset_index()
# meta-analytic test: mean r vs 0 across batches
def meta(g):
    d = df_ab[df_ab.gene == g]
    rr = d["r"].values
    if len(rr) < 2:
        return np.nan, np.nan
    z = np.arctanh(rr)
    se = 1.0 / np.sqrt(np.maximum(d["n"].values - 3, 1))
    w = 1 / se**2
    zm = (w * z).sum() / w.sum()
    sez = np.sqrt(1 / w.sum())
    p = 2 * (1 - stats.norm.cdf(abs(zm / sez)))
    return float(np.tanh(zm)), float(p)
agg[["meta_r", "meta_p"]] = agg["gene"].apply(lambda g: pd.Series(meta(g)))
agg = agg.sort_values("meta_r", ascending=False)
agg.to_csv(OUT + "snRNA_astro_GLS_meta_within_batch.csv", index=False)
print("\nastrocyte within-batch meta-analytic correlation with GLS (Fisher z, random-effects-free):")
print(agg.to_string(index=False))

# 2c. pseudobulk per (batch, celltype): GLS vs reactivity module
key = cov["batch"] + "|" + cov["celltype"]
pb = log.T.groupby(key).mean().T
pb_meta = cov.assign(key=key).groupby("key").agg(
    cond=("cond", "first"), celltype=("celltype", "first"), batch=("batch", "first"),
    n_cells=("cond", "size"))
pb = pb[pb_meta.index]
pb_astro = pb.loc[:, pb_meta.celltype == "astro"]
pb_meta_astro = pb_meta[pb_meta.celltype == "astro"]
react_score = pb_astro.loc[[g for g in react if g in pb_astro.index]].mean(axis=0)
glu_score = pb_astro.loc[[g for g in astro_mark if g in pb_astro.index]].mean(axis=0)
pb_tab = pd.DataFrame({"GLS": pb_astro.loc["GLS"], "reactivity_score": react_score, "glutamate_handling_score": glu_score,
                       "GFAP": pb_astro.loc["GFAP"], "SLC1A2": pb_astro.loc["SLC1A2"], "GLUL": pb_astro.loc["GLUL"]})
pb_tab = pb_tab.join(pb_meta_astro)
pb_tab.to_csv(OUT + "snRNA_astro_pseudobulk_by_batch.csv")
print("\nastrocyte pseudobulk per batch (log1p mean):")
print(pb_tab.to_string())

# 2d. AD vs control in astrocytes (per-cell and per-batch)
a_ad = alog.loc["GLS", astro[astro.cond == "AD"].index]
a_ct = alog.loc["GLS", astro[astro.cond == "ct"].index]
u, pu = stats.mannwhitneyu(a_ad, a_ct)
print(f"\nastro GLS single-cell AD vs ct: mean {a_ad.mean():.4f} vs {a_ct.mean():.4f}, U-p={pu:.3g}, n={len(a_ad)}/{len(a_ct)}")
d = pb_tab[pb_tab.cond == "AD"]["GLS"]; c = pb_tab[pb_tab.cond == "ct"]["GLS"]
t, pt = stats.ttest_ind(d, c, equal_var=False)
print(f"astro GLS pseudobulk AD vs ct: {d.mean():.4f} vs {c.mean():.4f}, Welch p={pt:.3g}, n={len(d)}/{len(c)}")
res["astro_singlecell_AD_vs_ct"] = dict(mean_AD=float(a_ad.mean()), mean_ct=float(a_ct.mean()), mannwhitney_p=float(pu), n_AD=len(a_ad), n_ct=len(a_ct))
res["astro_pseudobulk_AD_vs_ct"] = dict(mean_AD=float(d.mean()), mean_ct=float(c.mean()), welch_p=float(pt), n_AD=len(d), n_ct=len(c))

# 2e. astrocyte subclusters
sub_rows = []
for sc, idx in astro.groupby("subclust").groups.items():
    s = alog[idx]
    sub_rows.append(dict(subclust=sc, n=len(idx), GLS=s.loc["GLS"].mean(), GFAP=s.loc["GFAP"].mean(),
                         SLC1A2=s.loc["SLC1A2"].mean(), GLUL=s.loc["GLUL"].mean(),
                         reactivity=s.loc[[g for g in react if g in s.index]].mean(axis=0).mean(),
                         pct_GLS=(s.loc["GLS"] > 0).mean() * 100,
                         frac_AD=(astro.loc[idx, "cond"] == "AD").mean()))
df_sub = pd.DataFrame(sub_rows).sort_values("GLS", ascending=False)
df_sub.to_csv(OUT + "snRNA_astro_subclusters.csv", index=False)
print("\nastrocyte subclusters:")
print(df_sub.to_string(index=False))
r_sc, p_sc = stats.spearmanr(df_sub["GLS"], df_sub["reactivity"])
print(f"subcluster GLS vs reactivity Spearman r={r_sc:.3f}, p={p_sc:.3g} (n={len(df_sub)})")
res["astro_subcluster_GLS_vs_reactivity"] = dict(r=float(r_sc), p=float(p_sc), n=int(len(df_sub)))

# ---------- 3. neurons ----------
neu = cov[cov.celltype == "neuron"]
nlog = log[neu.index]
df_n_corr = corr_table(nlog, gene_list=exc + astro_mark + react)
df_n_corr["q_bh"] = bh(df_n_corr["p"].fillna(1.0).values)
df_n_corr.to_csv(OUT + "snRNA_neuron_GLS_singlecell_correlations.csv", index=False)
print("\nneuron single-cell Spearman with GLS:")
print(df_n_corr.sort_values("spearman_r", ascending=False).to_string(index=False))
n_ad = nlog.loc["GLS", neu[neu.cond == "AD"].index]; n_ct = nlog.loc["GLS", neu[neu.cond == "ct"].index]
u2, pu2 = stats.mannwhitneyu(n_ad, n_ct)
print(f"neuron GLS AD vs ct: {n_ad.mean():.4f} vs {n_ct.mean():.4f}, p={pu2:.3g}, n={len(n_ad)}/{len(n_ct)}")
res["neuron_singlecell_AD_vs_ct"] = dict(mean_AD=float(n_ad.mean()), mean_ct=float(n_ct.mean()), p=float(pu2), n_AD=len(n_ad), n_ct=len(n_ct))

# ---------- 4. all cell types: GLS AD vs ct ----------
rows = []
for c in sorted(cov.celltype.unique()):
    idx = cov[cov.celltype == c]
    if idx.cond.nunique() < 2:
        continue
    a = log.loc["GLS", idx[idx.cond == "AD"].index]; b = log.loc["GLS", idx[idx.cond == "ct"].index]
    u, p = stats.mannwhitneyu(a, b)
    rows.append(dict(celltype=c, n_AD=len(a), n_ct=len(b), mean_AD=a.mean(), mean_ct=b.mean(),
                     delta=a.mean() - b.mean(), p=p, pct_AD=(a > 0).mean() * 100, pct_ct=(b > 0).mean() * 100))
df_all = pd.DataFrame(rows)
df_all["q_bh"] = bh(df_all["p"].values)
df_all.to_csv(OUT + "snRNA_GLS_AD_vs_ct_by_celltype.csv", index=False)
print("\nGLS AD vs ct by cell type:")
print(df_all.to_string(index=False))

json.dump(res, open(OUT + "snRNA_summary.json", "w"), indent=1)
print("\nDONE")
