"""Link 1, replication cohorts: GSE32537 (Affy HuGene 1.0 ST; 119 IPF/UIP vs 50 control, with FVC/DLCO/SGRQ)
and GSE53845 (Agilent 4x44K; 40 IPF vs 8 control). Also random-effects meta-analysis of Cohen's d across
GSE47460 / GSE32537 / GSE53845.  Outputs: tables/GSE32537_*, tables/GSE53845_*, tables/meta_cohens_d.json
"""
import json, sys
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, "/app/analysis")
from geo_tools import read_series_matrix, collapse_to_genes, annot_map, bh, ols_full

T = "/app/analysis/tables/"
PANEL = ["TNIK", "MINK1", "COL1A1", "COL1A2", "COL3A1", "MMP7", "MUC5B", "CTHRC1", "ACTA2", "SFTPC", "AGER",
         "NKX2-1", "PECAM1", "PTPRC", "PDGFRB", "LUM", "ACTB", "GAPDH", "TBP", "RPLP0"]
summary = {}

def fit(Ydf, s, covars):
    Y = Ydf[s.index].T.values
    X = np.column_stack([np.ones(len(s)), s.ipf] + [s[c].values for c in covars]).astype(float)
    B, SE, t, p, df = ols_full(X, Y)
    r = pd.DataFrame({"coef": B[1], "se": SE[1], "t": t[1], "p": p[1]}, index=Ydf.index)
    r["q"] = bh(r.p)
    r["rank_abs_t"] = r.t.abs().rank(ascending=False).astype(int)
    return r, X

def cohens_d(v, ipf):
    a, b = v[ipf == 1], v[ipf == 0]
    sp = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    return (a.mean() - b.mean()) / sp

# ---------------- GSE32537 ----------------
expr, meta = read_series_matrix("/app/data/raw/GSE32537_series_matrix.txt.gz")
am = annot_map("/app/data/raw/annot/GPL6244.annot.gz")
am["ID"] = am["ID"].astype(str)
expr.index = expr.index.astype(str)
G, npr = collapse_to_genes(expr, am.rename(columns={"ENTREZ_GENE_ID": "E"}))
print("GSE32537 genes", G.shape, "probes mapped", am.ID.isin(expr.index).sum())
meta["ipf"] = (meta["final diagnosis"] == "IPF/UIP").astype(int)
meta["male"] = (meta["gender"] == "Male").astype(int)
meta["age"] = pd.to_numeric(meta["age"], errors="coerce")
meta["fvc"] = pd.to_numeric(meta["fvc pre-bronchodilator % predicted"], errors="coerce")
meta["dlco"] = pd.to_numeric(meta["dlco % predicted"], errors="coerce")
meta["sgrq"] = pd.to_numeric(meta["st. george's total score"], errors="coerce")
meta["smoke"] = (meta["smoking status"].isin(["former", "current"])).astype(int)
meta["rin"] = pd.to_numeric(meta["rin"], errors="coerce")
print(meta.ipf.value_counts().to_dict(), "FVC in IPF:", meta[(meta.ipf == 1)].fvc.notna().sum())
s = meta[meta["final diagnosis"].isin(["IPF/UIP", "control"])].copy()
s["ipf"] = (s["final diagnosis"] == "IPF/UIP").astype(int)
cov = ["age", "male", "smoke", "rin"]
for c in cov:
    s[c] = pd.to_numeric(s[c], errors="coerce").fillna(s[c].astype(float).mean())
r, X = fit(G, s, cov)
print("GSE32537 IPF vs control n=%d vs %d; q<0.05: %d" % (s.ipf.sum(), (1 - s.ipf).sum(), (r.q < 0.05).sum()))
tab = r.loc[[g for g in PANEL if g in r.index]]
print(tab.round(4).to_string())
tab.to_csv(T + "GSE32537_panel_IPF_vs_control.csv")
ipf = meta[meta.ipf == 1]
sev = {}
for var in ["fvc", "dlco", "sgrq"]:
    ok = ipf[var].notna().values
    x = ipf[var].values[ok].astype(float); y = G.loc["TNIK", ipf.index].values[ok]
    Z = np.column_stack([np.ones(ok.sum()), ipf.age.values[ok].astype(float), ipf.male.values[ok]])
    rx, ry = stats.rankdata(x), stats.rankdata(y)
    ex = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]; ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    sev[var] = dict(n=int(ok.sum()), spearman_rho=float(stats.spearmanr(x, y)[0]), p=float(stats.spearmanr(x, y)[1]),
                    partial_rho=float(stats.pearsonr(ex, ey)[0]), partial_p=float(stats.pearsonr(ex, ey)[1]))
    print(f"  GSE32537 TNIK vs {var}: {sev[var]}")
comp = {}
for g in ["COL1A1", "COL3A1", "MMP7", "MUC5B", "SFTPC", "AGER", "ACTB"]:
    if g in G.index:
        comp[g] = {var: [round(float(z), 3) for z in stats.spearmanr(ipf[var].fillna(ipf[var].median()), G.loc[g, ipf.index].fillna(G.loc[g].mean()))] for var in ["fvc", "dlco"]}
print("  comparators:", comp)
v = G.loc["TNIK", s.index].values
summary["GSE32537"] = dict(n_ipf=int(s.ipf.sum()), n_control=int((1 - s.ipf).sum()),
                           coef=r.loc["TNIK", "coef"], se=r.loc["TNIK", "se"], t=r.loc["TNIK", "t"], q=r.loc["TNIK", "q"],
                           rank=int(r.loc["TNIK", "rank_abs_t"]), cohens_d=cohens_d(v, s.ipf.values),
                           mean_ipf=float(v[s.ipf == 1].mean()), mean_control=float(v[s.ipf == 0].mean()),
                           severity=sev, comparators=comp)
G.to_pickle(T + "GSE32537_genes.pkl"); meta.to_pickle(T + "GSE32537_meta.pkl")

# ---------------- GSE53845 ----------------
expr, meta = read_series_matrix("/app/data/raw/GSE53845_series_matrix.txt.gz")
am = annot_map("/app/data/raw/annot/GPL6480.annot.gz")
G, npr = collapse_to_genes(expr, am)
print("GSE53845 genes", G.shape, "probes mapped", am.ID.astype(str).isin(expr.index).sum(), list(meta.columns))
meta["ipf"] = (meta["diagnosis"] == "IPF").astype(int)
meta["male"] = (meta["gender"] == "Male").astype(int)
meta["age"] = pd.to_numeric(meta.get("age", pd.Series(np.nan, index=meta.index)), errors="coerce")
s = meta.copy()
r, X = fit(G, s, ["male"])
print("GSE53845 IPF vs control n=%d vs %d; q<0.05: %d" % (s.ipf.sum(), (1 - s.ipf).sum(), (r.q < 0.05).sum()))
print(r.loc[[g for g in PANEL if g in r.index]].round(4).to_string())
r.loc[[g for g in PANEL if g in r.index]].to_csv(T + "GSE53845_panel_IPF_vs_control.csv")
v = G.loc["TNIK", s.index].values
summary["GSE53845"] = dict(n_ipf=int(s.ipf.sum()), n_control=int((1 - s.ipf).sum()),
                           coef=r.loc["TNIK", "coef"], se=r.loc["TNIK", "se"], t=r.loc["TNIK", "t"], q=r.loc["TNIK", "q"],
                           rank=int(r.loc["TNIK", "rank_abs_t"]), cohens_d=cohens_d(v, s.ipf.values),
                           mean_ipf=float(v[s.ipf == 1].mean()), mean_control=float(v[s.ipf == 0].mean()))

# ---------------- meta-analysis (random effects, DerSimonian-Laird) ----------------
m1 = json.load(open(T + "GSE47460_main.json"))
d1 = cohens_d(pd.read_pickle(T + "GSE47460_genes.pkl").loc["TNIK", pd.read_pickle(T + "GSE47460_meta.pkl").query("ipf==1 or group=='Control'").index].values,
              pd.read_pickle(T + "GSE47460_meta.pkl").query("ipf==1 or group=='Control'").ipf.values)
ds = np.array([d1, summary["GSE32537"]["cohens_d"], summary["GSE53845"]["cohens_d"]])
ns = np.array([[m1["n_ipf"], m1["n_control"]], [summary["GSE32537"]["n_ipf"], summary["GSE32537"]["n_control"]],
               [summary["GSE53845"]["n_ipf"], summary["GSE53845"]["n_control"]]])
var = 1 / ns[:, 0] + 1 / ns[:, 1] + ds ** 2 / (2 * (ns.sum(1) - 2))
w = 1 / var; mu = (w * ds).sum() / w.sum(); Q = (w * (ds - mu) ** 2).sum(); dfq = len(ds) - 1
C = w.sum() - (w ** 2).sum() / w.sum(); tau2 = max(0, (Q - dfq) / C)
wr = 1 / (var + tau2); mur = (wr * ds).sum() / wr.sum(); ser = np.sqrt(1 / wr.sum())
print("Cohen's d per cohort:", dict(zip(["GSE47460", "GSE32537", "GSE53845"], np.round(ds, 3))), "Q=%.2f (df=%d) p=%.3f" % (Q, dfq, stats.chi2.sf(Q, dfq)))
print("Random-effects d = %.3f (95%% CI %.3f to %.3f), tau2=%.3f" % (mur, mur - 1.96 * ser, mur + 1.96 * ser, tau2))
summary["meta_cohens_d"] = dict(per_cohort=dict(zip(["GSE47460", "GSE32537", "GSE53845"], ds.round(4).tolist())), Q=Q, Q_p=stats.chi2.sf(Q, dfq),
                                random_effects_d=mur, ci=[mur - 1.96 * ser, mur + 1.96 * ser], tau2=tau2)
json.dump(summary, open(T + "replication_summary.json", "w"), indent=1, default=float)
