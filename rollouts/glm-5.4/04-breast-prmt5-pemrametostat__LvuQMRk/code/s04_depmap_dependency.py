"""
Link 1: is PRMT5 a selective dependency in ER-positive, RB-deficient breast cancer?

Data: DepMap Public 24Q2 (Chronos gene effect, Avana), CCLE expression (log2 TPM+1),
damaging-mutation matrix, relative copy number, non-essential / common-essential controls.
Independent replication: Project Score / "Screen" gene effect (Sanger KY library).

ER status  : ESR1 expression, 2-component Gaussian mixture (cross-checked against the
             legacy ERpos/ERneg annotation and against the largest gap in the sorted values).
RB status  : (A) RB1 loss-of-function = damaging mutation OR relative copy number < 0.3
                 (homozygous deletion); (B) RB1 expression as a continuous variable.
"""
import json
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from sklearn.mixture import GaussianMixture

OUT = "/app/analysis/tables"
D = "/app/data/raw/depmap24q2"
res = {}
df = pd.read_pickle("/app/analysis/depmap24q2_permodel.pkl")
df["has_ge"] = df["PRMT5"].notna()

# ------------------------------------------------------------ ER status
b = df[(df.lineage == "Breast") & df.has_ge].copy()
esr = b["expr_ESR1"].dropna()
gm = GaussianMixture(2, random_state=0).fit(esr.values[:, None])
mu = np.sort(gm.means_.ravel())
# threshold = midpoint between the two component means, reported with the largest gap
order = np.sort(esr.values)
gaps = np.diff(order)
gap_thr = float((order[np.argmax(gaps)] + order[np.argmax(gaps) + 1]) / 2)
thr = float(gap_thr)  # primary definition: largest gap in sorted ESR1 (GMM kept for reference)
res["er_definition"] = {"gmm_means_log2tpm1": mu.round(2).tolist(), "gmm_threshold": round(thr, 2),
                        "largest_gap_between": [round(float(order[np.argmax(gaps)]), 2), round(float(order[np.argmax(gaps) + 1]), 2)],
                        "n_esr1_measured": int(len(esr))}
df["ER_pos"] = np.where(df["expr_ESR1"].isna(), np.nan, (df["expr_ESR1"] > thr).astype(float))
res["er_definition"]["agreement_with_legacy_annotation"] = float(
    pd.crosstab(df["ER_pos"], df["subtype_legacy_er"].str.startswith("ERpos")).pipe(
        lambda t: (t.loc[0.0, False] + t.loc[1.0, True]) / t.values.sum()))
res["er_definition"]["crosstab_gmm_vs_legacy"] = pd.crosstab(df["ER_pos"], df["subtype_legacy_er"].astype(str)).to_dict()

# ------------------------------------------------------------ RB status
df["RB1_lof"] = ((df["mut_RB1"].fillna(0) > 0) | (df["cn_RB1"] < 0.3)).astype(float)
df.loc[df["cn_RB1"].isna() & df["mut_RB1"].isna(), "RB1_lof"] = np.nan
df["RB1_homdel"] = (df["cn_RB1"] < 0.3).astype(float)
df["RB1_mut"] = (df["mut_RB1"].fillna(0) > 0).astype(float)
rb_expr = df["expr_RB1"].dropna()
df["RB1_low_expr"] = np.where(df["expr_RB1"].isna(), np.nan, (df["expr_RB1"] < rb_expr.quantile(0.10)).astype(float))
res["rb_definition"] = {"pancancer_n_RB1_mut": int(df.RB1_mut.sum()), "pancancer_n_RB1_homdel": int(df.RB1_homdel.sum()),
                        "pancancer_n_RB1_lof": int(df.RB1_lof.sum()),
                        "RB1_expr_pancancer_p10": round(float(rb_expr.quantile(0.10)), 2)}

# ------------------------------------------------------------ breast: group summary
b = df[(df.lineage == "Breast") & df.has_ge].copy()
b["ER"] = np.where(b.ER_pos == 1, "ER+", np.where(b.ER_pos == 0, "ER-", "NA"))
b["RB"] = np.where(b.RB1_lof == 1, "RB-lof", "RB-intact")
grp = b.groupby(["ER", "RB"])["PRMT5"].agg(["count", "mean", "median", "std"]).round(3)
print("Breast lines, PRMT5 gene effect by ER / RB group:\n", grp)
res["breast_groups_ER_x_RBlof"] = {f"{e}|{r}": {k: float(v) for k, v in row.items()} for (e, r), row in grp.iterrows()}
res["breast_lines"] = b.sort_values("expr_ESR1")[["name", "ER", "RB", "expr_ESR1", "expr_RB1", "cn_RB1", "mut_RB1",
                                                     "PRMT5", "mean_nonessential", "mean_common_essential"]].round(3).to_dict("records")

def welch(a, c):
    a, c = np.asarray(a, float), np.asarray(c, float)
    a, c = a[~np.isnan(a)], c[~np.isnan(c)]
    if len(a) < 2 or len(c) < 2:
        return {"n_a": int(len(a)), "n_b": int(len(c)), "note": "too few lines for a test",
                "mean_a": round(float(a.mean()), 3) if len(a) else None, "mean_b": round(float(c.mean()), 3) if len(c) else None}
    t = stats.ttest_ind(a, c, equal_var=False)
    diff = np.nanmean(a) - np.nanmean(c)
    pooled = np.sqrt((np.nanvar(a, ddof=1) + np.nanvar(c, ddof=1)) / 2)
    return {"n_a": int(np.sum(~np.isnan(a))), "n_b": int(np.sum(~np.isnan(c))), "mean_a": round(float(np.nanmean(a)), 3),
            "mean_b": round(float(np.nanmean(c)), 3), "diff": round(float(diff), 3),
            "cohen_d_pooled": round(float(diff / pooled), 3) if pooled > 0 else None,
            "p_welch": float(t.pvalue)}

er_pos, er_neg = b.loc[b.ER == "ER+", "PRMT5"].values, b.loc[b.ER == "ER-", "PRMT5"].values
res["breast_ER_effect"] = welch(er_pos, er_neg)
res["breast_ER_effect_mwu_p"] = float(stats.mannwhitneyu(er_pos, er_neg).pvalue)
# screen-quality controls by ER group
res["breast_ER_effect_controls"] = {
    "mean_nonessential": welch(b.loc[b.ER == "ER+", "mean_nonessential"], b.loc[b.ER == "ER-", "mean_nonessential"]),
    "mean_common_essential": welch(b.loc[b.ER == "ER+", "mean_common_essential"], b.loc[b.ER == "ER-", "mean_common_essential"])}

# OLS with interaction, RB as continuous expression (all RB1-lof breast lines are ER-)
bb = b.dropna(subset=["ER_pos", "expr_RB1", "PRMT5"]).copy()
X = pd.DataFrame({"ERpos": bb.ER_pos, "RB1_expr_z": (bb.expr_RB1 - bb.expr_RB1.mean()) / bb.expr_RB1.std()})
X["ERpos_x_RB1expr"] = X.ERpos * X.RB1_expr_z
fit = sm.OLS(bb.PRMT5.values, sm.add_constant(X)).fit()
res["breast_OLS_ER_x_RB1expr"] = {"n": int(len(bb)), "params": fit.params.round(3).tolist(),
                                   "bse": fit.bse.round(3).tolist(), "pvalues": fit.pvalues.round(4).tolist(),
                                   "param_names": list(fit.params.index),
                                   "note": "RB1 expression z-scored; positive interaction = weaker PRMT5 dependency in ER+ with higher RB1"}
# correlation of PRMT5 effect with RB1 expression within ER+ and ER-
res["breast_corr_PRMT5_vs_RB1expr"] = {}
for g in ["ER+", "ER-"]:
    s = b[b.ER == g].dropna(subset=["expr_RB1"])
    r, p = stats.pearsonr(s.expr_RB1, s.PRMT5)
    rs, ps = stats.spearmanr(s.expr_RB1, s.PRMT5)
    res["breast_corr_PRMT5_vs_RB1expr"][g] = {"n": int(len(s)), "pearson_r": round(float(r), 3), "pearson_p": float(p),
                                                "spearman_rho": round(float(rs), 3), "spearman_p": float(ps)}

# ------------------------------------------------------------ pan-cancer RB1 loss
pan = df[df.has_ge].copy()
lof, wt = pan.loc[pan.RB1_lof == 1, "PRMT5"], pan.loc[pan.RB1_lof == 0, "PRMT5"]
res["pancancer_RB1lof_effect"] = welch(lof, wt)
res["pancancer_RB1lof_effect_mwu_p"] = float(stats.mannwhitneyu(lof, wt).pvalue)
# lineage-stratified permutation: shuffle RB1-lof labels within lineage
rng = np.random.default_rng(0)
obs = lof.mean() - wt.mean()
lab = pan["RB1_lof"].values.copy()
ge = pan["PRMT5"].values
lin = pan["lineage"].values
cnt = 0
B = 20000
for _ in range(B):
    perm = lab.copy()
    for L in np.unique(lin):
        idx = np.where(lin == L)[0]
        perm[idx] = rng.permutation(perm[idx])
    d = ge[perm == 1].mean() - ge[perm == 0].mean()
    cnt += abs(d) >= abs(obs)
res["pancancer_RB1lof_effect"]["p_perm_within_lineage"] = (cnt + 1) / (B + 1)
res["pancancer_RB1lof_effect"]["lines_RB1lof"] = pan.loc[pan.RB1_lof == 1, ["name", "lineage", "PRMT5"]].round(3).to_dict("records")

# ------------------------------------------------------------ genome-wide: is PRMT5's ER/RB interaction special?
ge_all = pd.read_csv(f"{D}/CRISPRGeneEffect.csv", index_col=0, low_memory=False)
bbm = b.dropna(subset=["ER_pos", "expr_RB1"])
Xd = np.column_stack([np.ones(len(bbm)), bbm.ER_pos.values,
                      (bbm.expr_RB1 - bbm.expr_RB1.mean()).values / bbm.expr_RB1.std()])
Xd = np.column_stack([Xd, Xd[:, 1] * Xd[:, 2]])
Y = ge_all.loc[bbm.index].values.T  # genes x lines
Y = np.where(np.isnan(Y), np.nanmean(Y, axis=1, keepdims=True), Y)
beta, *_ = np.linalg.lstsq(Xd, Y.T, rcond=None)      # 4 x genes
resid = Y.T - Xd @ beta
dof = Xd.shape[0] - Xd.shape[1]
sigma2 = (resid ** 2).sum(0) / dof
XtX_inv = np.linalg.inv(Xd.T @ Xd)
se = np.sqrt(np.outer(np.diag(XtX_inv), sigma2))
tstat = beta / se
names = [c.split(" (")[0] for c in ge_all.columns]
ts = pd.DataFrame({"gene": names, "t_ER": tstat[1], "t_RB1expr": tstat[2], "t_interaction": tstat[3],
                   "b_ER": beta[1], "b_RB1expr": beta[2], "b_interaction": beta[3]})
ts["rank_abs_interaction"] = ts.t_interaction.abs().rank(ascending=False).astype(int)
abs_t = np.abs(ts.t_interaction.values)
ts["interaction_empirical_p_two_sided"] = (abs_t[:, None] <= abs_t[None, :]).sum(1) / len(abs_t)
ts.to_csv(f"{OUT}/breast_genome_wide_ER_RB_interaction_tstats.csv", index=False)
pr = ts[ts.gene == "PRMT5"].iloc[0]
res["breast_genome_wide"] = {"n_lines": int(len(bbm)), "n_genes": int(len(ts)),
                             "PRMT5": {"t_ER": round(float(pr.t_ER), 3), "t_RB1expr": round(float(pr.t_RB1expr), 3),
                                       "t_interaction": round(float(pr.t_interaction), 3),
                                       "rank_abs_interaction_of": [int(pr.rank_abs_interaction), int(len(ts))]},
                             "top_interaction_genes": ts.reindex(ts.t_interaction.abs().sort_values(ascending=False).index).head(15)[
                                 ["gene", "t_interaction", "t_ER"]].round(3).to_dict("records")}
print("PRMT5 among all genes in breast ER x RB1-expression interaction screen:", res["breast_genome_wide"]["PRMT5"])

# ------------------------------------------------------------ independent screen (Project Score, KY library)
scr = pd.read_csv(f"{D}/ScreenGeneEffect.csv", index_col=0, low_memory=False)
smap = pd.read_csv(f"{D}/CRISPRScreenMap.csv")
print("screen map columns:", list(smap.columns))
smap = smap.set_index(smap.columns[0])
sid_col, mid_col = smap.columns[0], [c for c in smap.columns if "ModelID" in c][0]
print("libraries in per-screen matrix:", pd.Series([i.split(".")[-1] for i in scr.index]).value_counts().to_dict())
col = [c for c in scr.columns if c.startswith("PRMT5 (")][0]
prmt5_scr = scr[col].to_frame("PRMT5_Score")
prmt5_scr["library"] = [i.split(".")[-1] for i in prmt5_scr.index]
prmt5_scr["ModelID"] = smap.loc[prmt5_scr.index, mid_col].values if sid_col in smap.index else prmt5_scr.index.map(smap[mid_col])
prmt5_scr = prmt5_scr.dropna(subset=["ModelID"])
for lib in sorted(prmt5_scr.library.unique()):
    sub = prmt5_scr[prmt5_scr.library == lib].groupby("ModelID")["PRMT5_Score"].mean()
    df[f"PRMT5_Screen_{lib}"] = sub
    print(lib, "models with PRMT5 score:", len(sub))
df["PRMT5_Score"] = df.get("PRMT5_Screen_KY01")
sb = df[(df.lineage == "Breast") & df.PRMT5_Score.notna()].copy()
res["replication_Score_KY"] = {"n_breast_lines": int(len(sb))}
res["replication_Score_KY"]["ER_effect"] = welch(sb.loc[sb.ER_pos == 1, "PRMT5_Score"].values, sb.loc[sb.ER_pos == 0, "PRMT5_Score"].values)
slof, swt = df.loc[df.RB1_lof == 1, "PRMT5_Score"], df.loc[df.RB1_lof == 0, "PRMT5_Score"]
res["replication_Score_KY"]["pancancer_RB1lof_effect"] = welch(slof.values, swt.values)
both = df.dropna(subset=["PRMT5", "PRMT5_Score"])
res["replication_Score_KY"]["corr_Avana_vs_KY_PRMT5_pancancer_pearson"] = round(float(stats.pearsonr(both.PRMT5, both.PRMT5_Score)[0]), 3)
json.dump(res, open(f"{OUT}/depmap_dependency_results.json", "w"), indent=1, default=float)
show = {k: v for k, v in res.items() if k not in ("breast_lines",)}
show["er_definition"] = {k: v for k, v in show["er_definition"].items() if k != "crosstab_gmm_vs_legacy"}
show["er_definition"]["breast_only_crosstab_gap_vs_legacy"] = pd.crosstab(df.loc[df.lineage == "Breast", "ER_pos"], df.loc[df.lineage == "Breast", "subtype_legacy_er"].astype(str)).to_dict()
for k in ("pancancer_RB1lof_effect",):
    show[k] = {kk: vv for kk, vv in show[k].items() if kk != "lines_RB1lof"}
print(json.dumps(show, indent=1, default=float))
