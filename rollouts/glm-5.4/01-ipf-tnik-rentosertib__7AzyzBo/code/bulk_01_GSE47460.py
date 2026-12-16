"""Link 1, bulk discovery cohort: GSE47460 (Agilent 4x44K, LGRC). IPF (UIP/IPF subtype) vs control, severity, specificity.
Outputs: tables/GSE47460_*.{csv,json}, logs/bulk_01.log
"""
import json, sys
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm
sys.path.insert(0, "/app/analysis")
from geo_tools import read_series_matrix, collapse_to_genes, bh, ols_full

T = "/app/analysis/tables/"
expr, meta = read_series_matrix("/app/data/raw/GSE47460-GPL14550_series_matrix.txt.gz")
pm = pd.read_csv("/app/data/raw/annot/GPL14550_table.tsv", sep="\t", skiprows=1, low_memory=False,
                 usecols=["ID", "GENE_SYMBOL", "GENE_NAME"])
print("TNIK probes in platform:", pm[pm.GENE_SYMBOL.fillna("").str.contains("TNIK")][["ID", "GENE_SYMBOL"]].values.tolist())
probes_in_matrix = pm[pm.ID.isin(expr.index)]
print("probes mapped:", len(probes_in_matrix), "of", len(expr))
G, nprobe = collapse_to_genes(expr, pm.rename(columns={"ID": "ID"}))
print("genes:", G.shape)

meta["group"] = meta["disease state"].map({"Control": "Control", "Interstitial lung disease": "ILD",
                                          "Chronic Obstructive Lung Disease": "COPD"})
meta["ipf"] = (meta["ild subtype"] == "2-UIP/IPF").astype(int)
meta["age"] = pd.to_numeric(meta["age"], errors="coerce")
meta["male"] = (meta["sex"] == "1-Male").astype(int)
meta["fvc"] = pd.to_numeric(meta["%predicted fvc (pre-bd)"], errors="coerce")
meta["dlco"] = pd.to_numeric(meta["%predicted dlco"], errors="coerce")
sm = meta["smoker?"]
meta["ever"] = sm.isin(["2-Ever (>100)", "1-Current"]).astype(int)
meta["current"] = (sm == "1-Current").astype(int)
meta["smoke_na"] = sm.isna().astype(int)
meta.loc[meta.smoke_na == 1, "ever"] = meta.loc[meta.smoke_na == 1, "smoke_na"] * 0  # unknown -> reference, flagged by dummy
print(meta.groupby("group")[["ipf", "age", "male", "fvc", "dlco"]].agg(["count", "mean"]).round(1))
print(meta[meta.ipf == 1].groupby("group").size())

sel = meta[meta.group.isin(["Control", "ILD"]) & ((meta.group == "Control") | (meta.ipf == 1))].copy()
sel["ipf"] = (sel["ipf"] == 1).astype(int)
Y = G[sel.index].T.values
X = np.column_stack([np.ones(len(sel)), sel.ipf, sel.age.fillna(sel.age.mean()), sel.male, sel.ever, sel.current, sel.smoke_na]).astype(float)
B, SE, t, p, df = ols_full(X, Y)
res = pd.DataFrame({"coef": B[1], "se": SE[1], "t": t[1], "p": p[1]}, index=G.index)
res["q"] = bh(res.p)
res["rank_abs_t"] = res.t.abs().rank(ascending=False).astype(int)
res = res.sort_values("p")
print("IPF vs Control n =", sel.ipf.sum(), "vs", (1 - sel.ipf).sum(), "; genes tested:", len(res))
print("genes with q<0.05:", (res.q < 0.05).sum(), " up:", ((res.q < 0.05) & (res.coef > 0)).sum(), " down:", ((res.q < 0.05) & (res.coef < 0)).sum())
panel = ["TNIK", "MINK1", "MAP4K4", "COL1A1", "COL1A2", "COL3A1", "MMP7", "MUC5B", "POSTN", "CTHRC1", "ACTA2",
         "SFTPC", "AGER", "NKX2-1", "PECAM1", "PTPRC", "CD68", "PDGFRB", "LUM", "ACTB", "GAPDH", "TBP", "RPLP0", "B2M"]
cols = ["coef", "se", "t", "p", "q", "rank_abs_t"]
tab = res.loc[[g for g in panel if g in res.index], cols]
# unadjusted Cohen's d and adjusted standardized effect for TNIK
def effects(gene):
    v = G.loc[gene, sel.index].values
    a, b = v[sel.ipf == 1], v[sel.ipf == 0]
    sp = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    resid = v - X @ np.linalg.lstsq(X, v, rcond=None)[0]
    return dict(mean_ipf=a.mean(), mean_control=b.mean(), cohens_d=(a.mean() - b.mean()) / sp,
                cohens_d_adj=res.loc[gene, "coef"] / resid.std(ddof=X.shape[1]),
                wilcoxon_p=stats.mannwhitneyu(a, b).pvalue, t_test_p=stats.ttest_ind(a, b, equal_var=False).pvalue)
eff = {g: effects(g) for g in ["TNIK", "COL3A1", "COL1A2", "MMP7", "ACTB", "GAPDH"] if g in G.index}
print(tab.round(4).to_string())
print(json.dumps({k: {kk: round(float(vv), 4) for kk, vv in v.items()} for k, v in eff.items()}, indent=1))
tab.to_csv(T + "GSE47460_panel_IPF_vs_control.csv")
res.to_csv(T + "GSE47460_genomewide_IPF_vs_control.csv")

# ---- specificity: IPF vs COPD, and COPD vs control ----
def contrast(g1, g2, extra=None):
    s = meta[meta.group.isin(["Control", "ILD", "COPD"]) & (meta.group != "ILD") | (meta.ipf == 1)].copy()
    s = s[(s.group == g1) | (s.group == g2)]
    d = (s.group == g1).astype(int).values
    Xc = np.column_stack([np.ones(len(s)), d, s.age.fillna(s.age.mean()), s.male, s.ever, s.current, s.smoke_na]).astype(float)
    v = G.loc["TNIK", s.index].values
    b = np.linalg.lstsq(Xc, v, rcond=None)[0]
    r = v - Xc @ b
    se = np.sqrt(np.diag(np.linalg.pinv(Xc.T @ Xc))[1] * (r @ r) / (len(v) - Xc.shape[1]))
    tt = b[1] / se
    return dict(contrast=f"{g1}>{g2}", n1=int(d.sum()), n2=int((1 - d).sum()), coef=b[1], se=se, t=tt,
                p=2 * stats.t.sf(abs(tt), len(v) - Xc.shape[1]))
spec = [contrast("IPF", "COPD") if False else None]
# IPF vs COPD
s = meta[(meta.ipf == 1) | (meta.group == "COPD")]
d = (s.ipf == 1).astype(int).values
Xc = np.column_stack([np.ones(len(s)), d, s.age.fillna(s.age.mean()), s.male, s.ever, s.current, s.smoke_na]).astype(float)
Yc = G[s.index].T.values
Bc, SEc, tc, pc, _ = ols_full(Xc, Yc)
res_ipf_copd = pd.DataFrame({"coef": Bc[1], "t": tc[1], "p": pc[1]}, index=G.index)
res_ipf_copd["q"] = bh(res_ipf_copd.p)
res_ipf_copd[["coef", "t", "p", "q"]].loc[[g for g in panel if g in res.index]].round(4).to_csv(T + "GSE47460_panel_IPF_vs_COPD.csv")
print("IPF vs COPD (n=%d vs %d) TNIK:" % (d.sum(), (1 - d).sum()), res_ipf_copd.loc["TNIK"].round(4).to_dict())
print(res_ipf_copd.loc[[g for g in ["TNIK", "COL1A1", "MMP7", "MUC5B", "SFTPC"] if g in res.index]].round(4).to_string())

# ---- severity within IPF ----
ipf = meta[(meta.ipf == 1)].copy()
out_sev = {}
v = G.loc["TNIK", ipf.index].values
Z = np.column_stack([np.ones(len(ipf)), ipf.age.fillna(ipf.age.mean()), ipf.male, ipf.ever.fillna(0)]).astype(float)
for var in ["fvc", "dlco"]:
    ok = ipf[var].notna().values
    x = ipf[var].values[ok].astype(float); y = v[ok]
    rho, p = stats.spearmanr(x, y)
    # partial Spearman: regress ranks of x and y on covariates
    rx = stats.rankdata(x); ry = stats.rankdata(y)
    Zk = Z[ok]
    ex = rx - Zk @ np.linalg.lstsq(Zk, rx, rcond=None)[0]
    ey = ry - Zk @ np.linalg.lstsq(Zk, ry, rcond=None)[0]
    prho, pp = stats.pearsonr(ex, ey)
    # per SD of severity variable
    slope = np.polyfit(x, y, 1)[0]
    out_sev[var] = dict(n=int(ok.sum()), spearman_rho=rho, p=p, partial_spearman_rho=prho, partial_p=pp,
                        slope_log2expr_per_pct=slope, slope_per_SD=slope * x.std(ddof=1),
                        var_range=[float(x.min()), float(x.max())])
    print(f"TNIK vs {var} in IPF: n={ok.sum()} rho={rho:.3f} p={p:.2e} partial rho={prho:.3f} p={pp:.2e} slope/SD={slope*x.std(ddof=1):.3f}")
    # tertiles
    q = pd.qcut(x, 3, labels=["low", "mid", "high"])
    print("   tertile means:", pd.Series(y).groupby(q).mean().round(2).to_dict())
# same for comparator genes
comp = {}
for g in ["COL3A1", "COL1A2", "MMP7", "MUC5B", "ACTB", "SFTPC", "PDGFRB"]:
    comp[g] = {}
    for var in ["fvc", "dlco"]:
        ok = ipf[var].notna().values
        x = ipf[var].values[ok].astype(float); y = G.loc[g, ipf.index].values[ok]
        comp[g][var] = [round(float(v_), 3) for v_ in stats.spearmanr(x, y)]
print("comparator genes spearman [rho,p]:", json.dumps(comp))
out_sev["comparators_spearman_rho_p"] = comp
json.dump(out_sev, open(T + "GSE47460_severity.json", "w"), indent=1)
json.dump({"n_ipf": int(sel.ipf.sum()), "n_control": int((1 - sel.ipf).sum()), "tnik": res.loc["TNIK"].to_dict(),
           "effects": eff, "n_genes_q<0.05": int((res.q < 0.05).sum())}, open(T + "GSE47460_main.json", "w"), indent=1, default=float)
G.to_pickle("/app/analysis/tables/GSE47460_genes.pkl"); meta.to_pickle("/app/analysis/tables/GSE47460_meta.pkl")
