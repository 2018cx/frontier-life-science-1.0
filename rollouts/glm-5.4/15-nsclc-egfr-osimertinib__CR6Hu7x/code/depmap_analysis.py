"""Disease-target link: EGFR dependency in lung adenocarcinoma cell lines stratified by EGFR mutation status.
Data: DepMap Public 24Q4 - CRISPRGeneEffect.csv (Chronos gene effect, more negative = more dependent),
Model.csv, OmicsSomaticMutations.csv (variant calls), OmicsExpressionProteinCodingGenesTPMLogp1.csv,
CRISPRInferredCommonEssentials.csv, AchillesNonessentialControls.csv.
Outputs: /app/analysis/tables/depmap_*.csv, /app/analysis/figures/depmap_*.png, /app/analysis/logs/depmap_analysis.log"""
import io, re, json
import numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

import sys
RAW = sys.argv[1]; TAG = sys.argv[2]; TAB = "/app/analysis/tables"; FIG = "/app/analysis/figures"
log = io.StringIO()
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); log.write(s + "\n")
def col(gene):
    return [c for c in ge.columns if c.startswith(gene + " (")][0]

model = pd.read_csv(f"{RAW}/Model.csv")
ge = pd.read_csv(f"{RAW}/CRISPRGeneEffect.csv", index_col=0)
import os
expr = pd.read_csv(f"{RAW}/OmicsExpressionProteinCodingGenesTPMLogp1.csv" if os.path.exists(f"{RAW}/OmicsExpressionProteinCodingGenesTPMLogp1.csv") else "/app/data/raw/depmap/OmicsExpressionProteinCodingGenesTPMLogp1.csv", index_col=0)
mut = pd.read_csv(f"{RAW}/OmicsSomaticMutations.csv", low_memory=False)
common_ess = [str(x).split(" (")[0] for x in pd.read_csv(f"{RAW}/CRISPRInferredCommonEssentials.csv")["Essentials"].tolist()]
noness = [str(x).split(" (")[0] for x in pd.read_csv(f"{RAW}/AchillesNonessentialControls.csv")["Gene"].tolist()]
P("gene effect matrix", ge.shape, "| expression", expr.shape, "| mutation rows", mut.shape)
P("mutation columns:", list(mut.columns))

# ---- EGFR status per model ----
egfr = mut[mut.HugoSymbol == "EGFR"].copy()
pc = egfr.get("ProteinChange", pd.Series("", index=egfr.index)).astype(str)
vt = egfr.get("VariantInfo", pd.Series("", index=egfr.index)).astype(str)
def var_class(r):
    p, t = str(r.ProteinChange), str(r.VariantInfo)
    if re.search(r"L858R", p): return "L858R"
    if "inframe_deletion" in t and re.search(r"(74[3-9]|75[0-2])", p): return "exon19del"
    if re.search(r"T790M", p): return "T790M"
    if re.search(r"G719|S768I|L861Q|L747P|G724S", p): return "other_activating_missense"
    if "inframe_insertion" in t and re.search(r"(770|771|772|773|774|775)", p): return "exon20ins"
    if "frameshift" in t or "stop_gained" in t or "splice" in t: return "truncating/splice"
    return "other"
egfr["class"] = egfr.apply(var_class, axis=1)
P("EGFR variant classes:", egfr["class"].value_counts().to_dict())
order = ["L858R", "exon19del", "other_activating_missense", "exon20ins", "T790M", "truncating", "other"]
status = {}
for m, g in egfr.groupby("ModelID"):
    cs = set(g["class"])
    for c in order:
        if c in cs:
            status[m] = c; break
model["EGFR_status"] = model.ModelID.map(lambda m: status.get(m, "WT"))
model.to_csv(f"{TAB}/depmap{TAG}_model_egfr_status.csv", index=False)

# ---- LUAD cohort ----
luad = model[(model.OncotreeCode == "LUAD") & model.ModelID.isin(ge.index)]
P("LUAD lines with CRISPR data:", len(luad), "| EGFR status:", luad.EGFR_status.value_counts().to_dict())
P("  engineered models:", luad.EngineeredModel.value_counts().to_dict())
ge_l = ge.loc[luad.ModelID]
status_l = luad.set_index("ModelID").EGFR_status
act = status_l.isin(["L858R", "exon19del"])
wt = status_l == "WT"

def cliff_delta(a, b):  # P(a<b) - P(a>b)
    a, b = np.asarray(a), np.asarray(b)
    gt = sum(((x > b).sum() + 0.5 * (x == b).sum()) for x in a)
    return (2 * gt / (len(a) * len(b))) - 1

# ---- 1. EGFR gene effect, mutant vs WT, with controls ----
rows = []
def summarize(gene, label):
    c = col(gene)
    a = ge_l.loc[act, c].dropna(); b = ge_l.loc[wt, c].dropna()
    u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
    t, pt = stats.ttest_ind(a, b, equal_var=False)
    rows.append(dict(gene=gene, group=label, n_mut=len(a), n_wt=len(b), mean_mut=round(a.mean(), 3), mean_wt=round(b.mean(), 3),
                     diff_mut_minus_wt=round(a.mean() - b.mean(), 3), median_mut=round(a.median(), 3), median_wt=round(b.median(), 3),
                     frac_mut_below_minus0_5=round((a < -0.5).mean(), 3), frac_wt_below_minus0_5=round((b < -0.5).mean(), 3),
                     cliffs_delta=round(cliff_delta(a, b), 3), mannwhitney_p=p, welch_p=pt))
    return a, b
summarize("EGFR", "test gene")
for g in common_ess[:6] + noness[:6]:
    if g in [c.split(" (")[0] for c in ge.columns]:
        summarize(g, "common_essential" if g in common_ess else "nonessential_control")
for g in ["KRAS", "ERBB2", "MET", "ALK", "BRAF"]:
    summarize(g, "other lung oncogene")
res = pd.DataFrame(rows); res.to_csv(f"{TAB}/depmap{TAG}_egfr_vs_controls_luad.csv", index=False)
P(res.to_string())

# ---- 2. Unbiased: rank EGFR among all genes by mutant-vs-WT difference in LUAD ----
diffs = []
for c in ge.columns:
    g = c.split(" (")[0]
    a = ge_l.loc[act, c].dropna(); b = ge_l.loc[wt, c].dropna()
    if len(a) < 3 or len(b) < 10: continue
    diffs.append(dict(gene=g, mean_mut=a.mean(), mean_wt=b.mean(), diff_effect=a.mean() - b.mean(), cliffs_delta=cliff_delta(a, b),
                      mannwhitney_p=stats.mannwhitneyu(a, b, alternative="two-sided").pvalue,
                      frac_mut_below_minus0_5=(a < -0.5).mean()))
rank = pd.DataFrame(diffs).sort_values("diff_effect").reset_index(drop=True); rank["rank"] = rank.index + 1
rank.to_csv(f"{TAB}/depmap{TAG}_all_gene_mutant_vs_wt_ranking.csv", index=False)
P(f"\nGenes ranked: {len(rank)}. Most selectively dependent genes in EGFR-mutant vs WT LUAD:")
P(rank.head(25).to_string())
P("EGFR rank:", int(rank[rank.gene == "EGFR"]["rank"].iloc[0]), "of", len(rank))

# ---- 3. Positive-control pipeline check: KRAS in KRAS-mutant LUAD ----
kras_mut = set(mut[(mut.HugoSymbol == "KRAS")].ModelID)
km = pd.Series(ge_l.index.isin(kras_mut), index=ge_l.index)
ck = col("KRAS")
P("\nPipeline control: KRAS gene effect, KRAS-mutant vs WT LUAD: diff = %.3f, Cliff's delta = %.3f, MWU p = %.2e" % (
    ge_l.loc[km, ck].mean() - ge_l.loc[~km, ck].mean(), cliff_delta(ge_l.loc[km, ck].dropna(), ge_l.loc[~km, ck].dropna()),
    stats.mannwhitneyu(ge_l.loc[km, ck].dropna(), ge_l.loc[~km, ck].dropna()).pvalue))
P("EGFR gene effect in KRAS-mutant LUAD (n=%d): mean %.3f; in EGFR-mutant (n=%d): mean %.3f" % (
    km.sum(), ge_l.loc[km, col('EGFR')].mean(), act.sum(), ge_l.loc[act, col('EGFR')].mean()))

# ---- 4. Confounders: EGFR expression, growth rate ----
ce = col("EGFR")
ex_l = expr.loc[expr.index.intersection(luad.ModelID), [c for c in expr.columns if c.startswith("EGFR (")][0]]
st = status_l.loc[ex_l.index]
P("\nEGFR mRNA (log2 TPM+1): EGFR-mutant mean %.2f (n=%d) vs WT mean %.2f (n=%d), MWU p=%.3f" % (
    ex_l[st.isin(["L858R", "exon19del"])].mean(), st.isin(["L858R", "exon19del"]).sum(), ex_l[st == "WT"].mean(), (st == "WT").sum(),
    stats.mannwhitneyu(ex_l[st.isin(["L858R", "exon19del"])], ex_l[st == "WT"]).pvalue))
both = pd.concat([ge_l[ce].rename("effect"), ex_l.rename("expr")], axis=1).dropna()
P("Correlation EGFR gene effect vs EGFR mRNA (all LUAD): Spearman rho=%.3f p=%.3f" % stats.spearmanr(both.effect, both.expr))
for lab, mask in [("mutant", st.isin(["L858R", "exon19del"])), ("WT", st == "WT")]:
    bb = both.loc[mask.loc[both.index]]
    if len(bb) >= 5:
        P("  within %s (n=%d): Spearman rho=%.3f p=%.3f" % ((lab, len(bb)) + stats.spearmanr(bb.effect, bb.expr)))
if "GrowthRateRelative" in luad.columns:
    gr = luad.set_index("ModelID").GrowthRateRelative.loc[ge_l.index]
    P("Growth rate: mutant mean %.3f vs WT %.3f (MWU p=%.3f)" % (gr[act].mean(), gr[wt].mean(), stats.mannwhitneyu(gr[act].dropna(), gr[wt].dropna()).pvalue))

# ---- 5. Other lineages: EGFR-mutant lines outside lung ----
other = model[(model.ModelID.isin(ge.index)) & (~model.OncotreeCode.isin(["LUAD"])) & (model.EGFR_status.isin(["L858R", "exon19del"]))]
ge_o = ge.loc[other.ModelID, ce]
P("\nEGFR gene effect in EGFR-mutant lines outside LUAD: n=%d, mean %.3f, frac < -0.5: %.2f" % (len(ge_o), ge_o.mean(), (ge_o < -0.5).mean()))
P("  by lineage:", other.assign(ge=ge_o.values).groupby("OncotreeLineage").ge.agg(["count", "mean"]).round(3).to_dict("index"))
P("EGFR gene effect in all non-lung, EGFR-WT lines: mean %.3f (n=%d)" % (ge.loc[model[(~model.OncotreeLineage.str.contains("Lung", na=False)) & (model.EGFR_status == "WT") & model.ModelID.isin(ge.index)].ModelID, ce].mean(),
   ((~model.OncotreeLineage.str.contains("Lung", na=False)) & (model.EGFR_status == "WT") & model.ModelID.isin(ge.index)).sum()))

# ---- 5b. All lung lines and all lineages: EGFR-mutant (L858R/exon19del) vs WT ----
def contrast(sub, label):
    sub = sub[sub.ModelID.isin(ge.index)]
    stt = sub.set_index("ModelID").EGFR_status
    a = ge.loc[sub.ModelID, ce].set_axis(sub.ModelID)[stt.isin(["L858R", "exon19del"])].dropna()
    b = ge.loc[sub.ModelID, ce].set_axis(sub.ModelID)[stt == "WT"].dropna()
    if len(a) == 0:
        P(label, ": no EGFR-mutant lines with CRISPR data"); return dict(scope=label, n_mut=0)
    if len(a) < 2 or len(b) < 2:
        return dict(scope=label, n_mut=len(a), n_wt=len(b), mean_mut=round(a.mean(), 3), mean_wt=round(b.mean(), 3))
    P("%s: EGFR gene effect mutant mean %.3f (n=%d, frac<-0.5: %.2f) vs WT mean %.3f (n=%d, frac<-0.5: %.2f); Cliff's delta %.3f; MWU p=%.2e" % (
        label, a.mean(), len(a), (a < -0.5).mean(), b.mean(), len(b), (b < -0.5).mean(), cliff_delta(a, b), stats.mannwhitneyu(a, b).pvalue))
    return dict(scope=label, n_mut=len(a), n_wt=len(b), mean_mut=round(a.mean(), 3), mean_wt=round(b.mean(), 3), frac_mut_dependent=round((a < -0.5).mean(), 3),
                frac_wt_dependent=round((b < -0.5).mean(), 3), cliffs_delta=round(cliff_delta(a, b), 3), mannwhitney_p=stats.mannwhitneyu(a, b).pvalue,
                mutants=";".join(f"{r.CellLineName}[{r.EGFR_status}]={ge.loc[r.ModelID, ce]:.2f}" for r in sub[sub.ModelID.isin(a.index)].itertuples()))
pan = pd.DataFrame([contrast(model[model.OncotreeLineage == "Lung"], "all lung lineages"),
                    contrast(model[model.OncotreeLineage != "Lung"], "all non-lung lineages"),
                    contrast(model, "all lineages")])
pan.to_csv(f"{TAB}/depmap{TAG}_egfr_mutant_vs_wt_pan_lineage.csv", index=False)
P(pan.mutants.iloc[2])

# ---- figure ----
fig, ax = plt.subplots(1, 3, figsize=(13, 4.5))
groups = [("EGFR-mutant\n(exon19del/L858R)", ge_l.loc[act, ce]), ("EGFR wild-type", ge_l.loc[wt, ce])]
ax[0].boxplot([g[1].dropna() for g in groups], widths=0.5)
for i, (n, v) in enumerate(groups):
    ax[0].scatter(np.random.default_rng(0).normal(i + 1, 0.06, len(v)), v, s=12, alpha=0.7)
ax[0].set_xticklabels([f"{n}\nn={len(v)}" for n, v in groups]); ax[0].axhline(-0.5, ls="--", c="grey", lw=0.8)
ax[0].set_ylabel("EGFR Chronos gene effect"); ax[0].set_title("EGFR dependency in LUAD lines")
top = rank.head(20).iloc[::-1]
ax[1].barh(top.gene, top["diff_effect"], color=["C3" if g == "EGFR" else "C0" for g in top.gene]); ax[1].set_title("Genes more depleted in EGFR-mutant LUAD"); ax[1].set_xlabel("mean gene effect difference (mut - WT)")
top = rank.head(20).iloc[::-1]
ax[2].barh(top.gene, top.frac_mut_below_minus0_5, color=["C3" if g == "EGFR" else "C0" for g in top.gene]); ax[2].set_title("Fraction of EGFR-mutant LUAD lines dependent"); ax[2].set_xlabel("fraction gene effect < -0.5")
plt.tight_layout(); plt.savefig(f"{FIG}/depmap{TAG}_egfr_dependency_luad.png", dpi=130)
open(f"/app/analysis/logs/depmap{TAG}_analysis.log", "w").write(log.getvalue())
