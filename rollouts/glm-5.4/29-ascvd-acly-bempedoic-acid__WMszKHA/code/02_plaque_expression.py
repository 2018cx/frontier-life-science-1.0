"""Link 1 tissue expression: GSE100927 (Agilent 8x60k, 104 peripheral-artery samples: atherosclerotic
femoral/carotid/infra-popliteal lesions vs matched control arteries from donors).  Series matrix holds
LOWESS-normalised, replicate-averanged processed signals.  Here: log2, per-probe OLS with territory + sex
covariates, empirical Bayes moderation of standard errors (limma-style, implemented in numpy) for stability."""
import gzip, numpy as np, pandas as pd, statsmodels.api as sm
from scipy import stats
f = "/app/data/raw/GSE100927_series_matrix.txt.gz"
rows = []; meta = {"title": [], "tissue": [], "sex": []}
with gzip.open(f, "rt") as fh:
    for line in fh:
        if line.startswith("!Sample_title"): meta["title"] = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
        if line.startswith("!Sample_characteristics_ch1"):
            v = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            if v[0].startswith("tissue"): meta["tissue"] = v
            elif v[0].startswith("gender"): meta["sex"] = v
        if line.startswith('"ID_REF"'): cols = [x.strip('"') for x in line.rstrip("\n").split("\t")]; continue
        if line.startswith('"A_'):
            p = line.rstrip("\n").split("\t"); rows.append((p[0].strip('"'), *[float(x) if x not in ("null", "NA") else np.nan for x in p[1:]]))
expr = pd.DataFrame(rows, columns=["probe"] + cols[1:]).set_index("probe")
# probe -> symbol from the GPL17077 platform table (GEO)
sym = {}
with open("/app/data/raw/GPL17077_table.txt") as fh:
    on = False
    for line in fh:
        if line.startswith("!platform_table_begin"): on = True; continue
        if line.startswith("!platform_table_end"): break
        if on:
            p = line.rstrip("\n").split("\t")
            if p[0] != "ID": sym[p[0]] = p[6]
expr["symbol"] = [sym.get(i, "") for i in expr.index]
print("probes", expr.shape, "samples", len(cols) - 2)
X = expr.drop(columns=["symbol"]).values.T  # matrix values are already log2 (range ~2-13)
tissue = np.array([t.split(": ", 1)[1] for t in meta["tissue"]]); sex = np.array([s.split(": ", 1)[1] for s in meta["sex"]])
cond = np.where(np.char.startswith(tissue, "Athero"), 1, 0)
terr = np.array(["femoral" if "femoral" in t else ("carotid" if "carotid" in t else "infra") for t in tissue])
print(pd.crosstab(cond, terr)); print(pd.crosstab(cond, sex))
D = pd.DataFrame({"cond": cond, "male": (sex == "male").astype(int), "carotid": (terr == "carotid").astype(int), "infra": (terr == "infra").astype(int)})
design = sm.add_constant(D)
def fit(y):
    m = sm.OLS(y, design.values).fit(); return m.params[1], m.bse[1], m.pvalues[1], m.rsquared
res = np.array([fit(X[:, j]) for j in range(X.shape[1])])
res = pd.DataFrame(res, columns=["beta", "se", "p", "r2"], index=expr.index); res["symbol"] = expr["symbol"].values; res["t"] = res.beta / res.se
# limma-style variance moderation (Smyth 2004, fitFDist by moment matching on log variances)
from scipy.special import polygamma, digamma
v = res.se.values ** 2; df = len(cond) - 5; z = np.log(v)
e = z.mean() - digamma(df / 2) + np.log(df / 2); evar = z.var(ddof=1) - polygamma(1, df / 2)
if evar > 0:
    lo, hi = 1e-3, 1e4
    for _ in range(100):
        mid = (lo + hi) / 2
        if polygamma(1, mid / 2) > evar: lo = mid
        else: hi = mid
    d0 = (lo + hi) / 2
else: d0 = 1e4
s02 = np.exp(e + digamma(d0 / 2) - np.log(d0 / 2))
s2_post = (d0 * s02 + df * v) / (d0 + df)
print(f"prior: d0={d0:.2f}, s02={s02:.3g} (median residual var {np.median(v):.3g})")
res["se_mod"] = np.sqrt(s2_post); res["t_mod"] = res.beta / res.se_mod
res["p_mod"] = 2 * stats.t.sf(np.abs(res.t_mod), df + d0)
res["q"] = stats.false_discovery_control(res.p_mod.values)
res["mean_log2_ctrl"] = X[cond == 0].mean(0); res["mean_log2_athero"] = X[cond == 1].mean(0)
res.to_csv("/app/analysis/tables/GSE100927_all_probes_DE.csv")
genes = ["ACLY", "SLC27A3", "SLC27A2", "SLC27A1", "HMGCR", "LDLR", "SREBF2", "CD68", "ACTA2", "MYH11", "PECAM1", "FASN", "ACACA", "ABCA1"]
pd.set_option("display.width", 250)
sel = res[res.symbol.isin(genes)].sort_values(["symbol", "p"])
print(sel[["symbol", "beta", "se", "p", "p_mod", "q", "t_mod", "mean_log2_ctrl", "mean_log2_athero"]].round(4).to_string())
print("genes with q<0.05:", (res["q"] < 0.05).sum(), "of", len(res), "; ACLY rank of |t|:", (res.t_mod.abs().rank(ascending=False)[res.symbol == "ACLY"]).values)
print("ACLY log2FC percentile among all probes:", (res.beta < res[res.symbol == "ACLY"].beta.max()).mean())
