"""
Link 1, context and controls.
 1. Is PRMT5 dependency in breast lines "selective"?  Compare with the pan-cancer
    distribution, with the common-essential control, and across lineages.
 2. Positive control for the whole pipeline: MTAP loss -> PRMT5 dependency (an
    established biomarker of PRMT5 dependency), tested with the same lineage-stratified
    permutation in both the Avana and the KY libraries.
 3. ER-positive lines across lineages (ESR1-high) vs ESR1-low within the same lineages.
 4. RB-pathway markers in breast lines: which of RB1 expression, CDKN2A status,
    CCND1 / CCNE1 / E2F expression tracks PRMT5 dependency (Spearman, BH-FDR).
"""
import json
import numpy as np
import pandas as pd
from scipy import stats

OUT = "/app/analysis/tables"
df = pd.read_pickle("/app/analysis/depmap24q2_permodel.pkl")
# re-derive ER / RB definitions exactly as in s04
esr = df.loc[df.lineage == "Breast", "expr_ESR1"].dropna().values
o = np.sort(esr)
thr = (o[np.argmax(np.diff(o))] + o[np.argmax(np.diff(o)) + 1]) / 2
df["ER_pos"] = np.where(df["expr_ESR1"].isna(), np.nan, (df["expr_ESR1"] > thr).astype(float))
df["RB1_lof"] = ((df["mut_RB1"].fillna(0) > 0) | (df["cn_RB1"] < 0.3)).astype(float)
df["MTAP_lof"] = ((df["mut_MTAP"].fillna(0) > 0) | (df["cn_MTAP"] < 0.3)).astype(float)
df["KY"] = df["PRMT5_Screen_KY01"]
res = {}

def strat_perm(lab, ge, lin, B=20000, seed=0):
    rng = np.random.default_rng(seed)
    ok = ~np.isnan(ge) & ~np.isnan(lab)
    lab, ge, lin = lab[ok], ge[ok], lin[ok]
    obs = ge[lab == 1].mean() - ge[lab == 0].mean()
    cnt = 0
    for _ in range(B):
        perm = lab.copy()
        for L in np.unique(lin):
            idx = np.where(lin == L)[0]
            perm[idx] = rng.permutation(perm[idx])
        cnt += abs(ge[perm == 1].mean() - ge[perm == 0].mean()) >= abs(obs)
    return {"n_lof": int((lab == 1).sum()), "n_other": int((lab == 0).sum()),
            "mean_lof": round(float(ge[lab == 1].mean()), 3), "mean_other": round(float(ge[lab == 0].mean()), 3),
            "diff": round(float(obs), 3), "p_perm_within_lineage": (cnt + 1) / (B + 1)}

# ---------------------------------------------------------------- 1. context
pan = df.dropna(subset=["PRMT5"])
res["prmt5_pancancer"] = {"n": int(len(pan)), "mean": round(float(pan.PRMT5.mean()), 3),
                          "median": round(float(pan.PRMT5.median()), 3),
                          "frac_lines_effect_below_-0.5": round(float((pan.PRMT5 < -0.5).mean()), 3),
                          "frac_lines_effect_below_-1": round(float((pan.PRMT5 < -1).mean()), 3),
                          "mean_common_essential_all_lines": round(float(pan.mean_common_essential.mean()), 3),
                          "mean_nonessential_all_lines": round(float(pan.mean_nonessential.mean()), 3)}
lin_mean = pan.groupby("lineage")["PRMT5"].agg(["count", "mean"]).sort_values("mean")
res["prmt5_by_lineage"] = {k: {"n": int(r["count"]), "mean": round(float(r["mean"]), 3)} for k, r in lin_mean.iterrows()}
res["prmt5_breast_rank_among_lineages_most_dependent_first"] = int((lin_mean["mean"] < lin_mean.loc["Breast", "mean"]).sum() + 1)
res["prmt5_n_lineages"] = int(len(lin_mean))
res["breast_mean_common_essential_minus_PRMT5"] = round(float(pan.loc[pan.lineage == "Breast", "mean_common_essential"].mean()
                                                               - pan.loc[pan.lineage == "Breast", "PRMT5"].mean()), 3)
ess = pd.read_csv("/app/data/raw/depmap24q2/AchillesCommonEssentialControls.csv", index_col=0)
res["prmt5_in_common_essential_control_list"] = bool(any(c.startswith("PRMT5 (") for c in ess.index))
b = pan[pan.lineage == "Breast"]
res["breast_PRMT5_in_pancancer_distribution"] = {
    "median_percentile_of_breast_lines": round(float(np.median(stats.rankdata(pan.PRMT5)[pan.lineage == "Breast"] / len(pan))), 3),
    "frac_breast_lines_more_dependent_than_pancancer_median": round(float((b.PRMT5 < pan.PRMT5.median()).mean()), 3),
    "frac_breast_lines_with_PRMT5_effect_below_-0.5": round(float((b.PRMT5 < -0.5).mean()), 3)}

# ---------------------------------------------------------------- 2. positive control
res["positive_control_MTAP_loss_vs_PRMT5"] = {
    "Avana": strat_perm(df.MTAP_lof.values, df.PRMT5.values, df.lineage.values),
    "KY": strat_perm(df.MTAP_lof.values, df.KY.values, df.lineage.values)}
res["test_RB1_loss_vs_PRMT5"] = {"Avana": strat_perm(df.RB1_lof.values, df.PRMT5.values, df.lineage.values),
                                  "KY": strat_perm(df.RB1_lof.values, df.KY.values, df.lineage.values)}
# the same RB1-loss contrast for a few other genes as a reference for effect size
ge_all = pd.read_csv("/app/data/raw/depmap24q2/CRISPRGeneEffect.csv", index_col=0, low_memory=False)
ref = {}
for g in ["PRMT5", "WDR77", "MAT2A", "RB1", "E2F1", "CDK4", "CDK6", "CCNE1", "TP53", "MYC", "MTAP"]:
    c = [c for c in ge_all.columns if c.split(" (")[0] == g][0]
    ref[g] = strat_perm(df.RB1_lof.values, ge_all.loc[df.index, c].values, df.lineage.values, B=5000)
res["RB1_loss_contrast_reference_genes_Avana"] = ref

# ---------------------------------------------------------------- 3. ER+ across lineages
er_lines = df.dropna(subset=["ER_pos", "PRMT5"])
er_lines = er_lines[er_lines.lineage.isin(er_lines.groupby("lineage").ER_pos.agg(lambda s: 0 < s.mean() < 1).index)]
res["ERpos_across_lineages"] = {
    "lineages_included": sorted(er_lines.lineage.unique().tolist()),
    "n_ERpos": int((er_lines.ER_pos == 1).sum()), "n_ERneg": int((er_lines.ER_pos == 0).sum())}
res["ERpos_across_lineages"].update(strat_perm(er_lines.ER_pos.values, er_lines.PRMT5.values, er_lines.lineage.values))
res["ERpos_across_lineages"]["by_lineage"] = {
    L: {"n_ERpos": int((g.ER_pos == 1).sum()), "n_ERneg": int((g.ER_pos == 0).sum()),
        "mean_ERpos": round(float(g.loc[g.ER_pos == 1, "PRMT5"].mean()), 3) if (g.ER_pos == 1).any() else None,
        "mean_ERneg": round(float(g.loc[g.ER_pos == 0, "PRMT5"].mean()), 3) if (g.ER_pos == 0).any() else None}
    for L, g in er_lines.groupby("lineage")}
ek = er_lines.dropna(subset=["KY"])
res["ERpos_across_lineages"]["KY_replication"] = strat_perm(ek.ER_pos.values, ek.KY.values, ek.lineage.values)

# ---------------------------------------------------------------- 4. RB-pathway markers in breast
bb = df[(df.lineage == "Breast")].dropna(subset=["PRMT5"])
markers = {"RB1 expression": "expr_RB1", "RB1 copy number": "cn_RB1", "CDKN2A copy number": "cn_CDKN2A",
           "CDKN2A expression": "expr_CDKN2A", "CCND1 expression": "expr_CCND1", "CCNE1 expression": "expr_CCNE1",
           "CDKN1A expression": "expr_CDKN1A", "E2F1 expression": "expr_E2F1", "E2F3 expression": "expr_E2F3",
           "ESR1 expression": "expr_ESR1", "PRMT5 expression": "expr_PRMT5", "PRMT5 copy number": "cn_PRMT5",
           "MTAP copy number": "cn_MTAP"}
rows = []
for nm, c in markers.items():
    s = bb.dropna(subset=[c])
    rho, p = stats.spearmanr(s[c], s.PRMT5)
    rows.append({"marker": nm, "n": int(len(s)), "spearman_rho": round(float(rho), 3), "p": float(p)})
mk = pd.DataFrame(rows).sort_values("p").reset_index(drop=True)
mk["BH_fdr"] = np.minimum.accumulate((mk.p * len(mk) / np.arange(1, len(mk) + 1)).values[::-1])[::-1]
mk.to_csv(f"{OUT}/breast_PRMT5_vs_RBpathway_markers.csv", index=False)
res["breast_RBpathway_markers"] = mk.round(4).to_dict("records")
json.dump(res, open(f"{OUT}/depmap_context_controls.json", "w"), indent=1, default=float)
print(json.dumps(res, indent=1, default=float))
