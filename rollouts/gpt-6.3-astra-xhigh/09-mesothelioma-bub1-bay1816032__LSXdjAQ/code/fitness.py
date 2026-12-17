from panels import *
import numpy as np, pandas as pd, os, statsmodels.formula.api as smf
from scipy import stats
from scipy.stats import spearmanr

os.chdir("/app/analysis")
np.set_printoptions(precision=4)
rng = np.random.default_rng(461)
rd = lambda x: pd.read_csv(x, sep="\t", index_col=0)
m = rd("Avana_models.tsv").join(rd("cn.tsv"))
b = rd("Avana_BUB1_guides.tsv")
c = rd("chronos.tsv")
m["chronos"] = c.BUB1
m["isMPM"] = (m.group == "MPM").astype(int)
m["batch4"] = (m.pDNABatch == "Avana-4").astype(int)
j = m[m.group == "MPM"]
g = b.loc[b.group == "MPM"].groupby("ModelID").mean(numeric_only=True)
print("guide n negative", g.lt(0).sum().tolist(), "mismatch", g.isna().sum().sum())
print("leave out guide, min/max median among MPM & count neg")
for col in g:
    s = (
        b[b.group == "MPM"]
        .drop(columns=[col, "group", "ModelID"])
        .median(axis=1)
        .groupby(b.ModelID)
        .mean()
    )
    print(col[:5], s.median(), (s < 0).sum())
print(
    "model scaled, unscaled, local, reanalysis (median,bootstrap 95, sign p, negative)"
)
for col in ["BUB1", "BUB1_LFC", "local_adjusted", "chronos"]:
    v = j[col].to_numpy()
    ci = np.percentile(np.median(rng.choice(v, (20000, len(v))), axis=1), [2.5, 97.5])
    print(col, np.median(v), ci, stats.binomtest(sum(v < 0), len(v)).pvalue, sum(v < 0))
print("raw vs Chronos", spearmanr(j.BUB1, j.chronos))
print(
    "mpm v all group estimates",
    m.groupby("group")[["BUB1", "BUB1_LFC", "ce", "local_adjusted", "chronos"]]
    .median()
    .round(4)
    .to_string(),
)
for col in ["BUB1", "local_adjusted", "chronos"]:
    t = m[
        m.group.isin(["MPM", "other"]) & m.pDNABatch.isin(["Avana-3", "Avana-4"])
    ].copy()
    print(
        "batch medians",
        col,
        t.groupby(["pDNABatch", "group"])[col].median().round(4).to_dict(),
    )
    print("counts", t.groupby(["pDNABatch", "group"]).size().to_dict())
    fit = smf.ols(f"{col} ~ isMPM + batch4", data=t).fit(
        cov_type="cluster", cov_kwds={"groups": t.PatientID}
    )
    print(
        "adj MPM-other (n patients),95CI,p",
        t.PatientID.nunique(),
        fit.params.isMPM,
        fit.conf_int().loc["isMPM"].values,
        fit.pvalues.isMPM,
    )
L = rd("Avana_mpm_all.tsv.gz")
E = pd.read_csv("raw/AchillesCommonEssentialControls.csv").Gene
N = pd.read_csv("raw/AchillesNonessentialControls.csv").Gene
print(
    "whole genes empirical control: median of model scores across lines for each gene:"
)
for name, gs in [("CE", E), ("NE", N), ("background", L.columns)]:
    vv = L[L.columns.intersection(gs)].dropna(axis=1, thresh=18).median()
    print(
        name, len(vv), np.percentile(vv, [2.5, 50, 97.5]), (vv <= j.BUB1.median()).sum()
    )
print("RPE1 clones")
rpe = m[m.CellLineName.str.startswith("RPE1")].copy()
print(
    rpe[["CellLineName", "seqs", "BUB1", "chronos", "arms_baseline"]]
    .round(3)
    .to_string()
)
rpe["trisomy"] = ~rpe.CellLineName.isin(["RPE1-ss48", "RPE1-ss77"])
print(rpe.groupby("trisomy")[["BUB1", "chronos"]].mean())
# rank correlations: for small groups permute model labels, two-sided; Spearman partials on ranks


def rankcorr(x, y):
    xy = pd.DataFrame({"x": x, "y": y}).dropna()
    a, b = xy.rank().values.T.copy()
    a -= a.mean()
    b -= b.mean()
    d = np.linalg.norm(a) * np.linalg.norm(b)
    rho = np.dot(a, b) / d
    if len(xy) <= 25:
        co = rng.permuted(np.tile(a, (50000, 1)), axis=1) @ b / d
        p = (1 + np.sum(abs(co) >= abs(rho) - 1e-12)) / 50001
    else:
        p = spearmanr(a, b).pvalue
    return [len(a), round(rho, 4), round(p, 6)]


for col in ["BUB1", "local_adjusted", "chronos"]:
    print(
        "MPM burden",
        col,
        {
            name: rankcorr(j[col], j[name])
            for name in [
                "arms_baseline",
                "arms_modal",
                "frac_baseline",
                "ploidy",
                "local",
            ]
        },
    )
    for name in ["arms_baseline", "arms_modal"]:
        u = j[[col, name, "ploidy", "batch4", "local"]].dropna()
        fit = smf.ols(f"{col}~{name}+ploidy+batch4+local", u).fit(cov_type="HC3")
        print(
            name,
            "MPM slope/10 arms, CI, p",
            fit.params[name] * 10,
            fit.conf_int().loc[name].values * 10,
            fit.pvalues[name],
        )
        u = m[(m.group == "other")].dropna(subset=[col, name, "ploidy", "local"])
        fit = smf.ols(
            f"{col}~{name}+ploidy+C(pDNABatch)+local+C(OncotreeLineage)", u
        ).fit(cov_type="cluster", cov_kwds={"groups": u.PatientID})
        print(
            name,
            "other n, adj slope/10 arms, CI, p",
            len(u),
            fit.params[name] * 10,
            fit.conf_int().loc[name].values * 10,
            fit.pvalues[name],
        )
for name, a in [
    ("raw", m),
    (
        "Chronos",
        c.join(m[["group", "pDNABatch", "PatientID", "OncotreeLineage"]], how="inner"),
    ),
]:
    a = a.copy()
    for lab, gs in list(panels.items())[:3]:
        a[lab] = a[gs].rank(pct=True).mean(axis=1)
    for group in ["MPM", "other"]:
        t = a[a.group == group]
        print(
            name,
            group,
            "rank rho,p",
            {
                k: rankcorr(t.BUB1, t[k])
                for k in ["SAC", "mitosis", "replication"] + sac
            },
        )
        t = t.copy()
        t["BUB1_rank"] = t.BUB1.rank(pct=True)
        fit = smf.ols(
            "BUB1_rank ~ SAC + mitosis + replication + C(pDNABatch)"
            + (" + C(OncotreeLineage)" if group == "other" else ""),
            t,
        ).fit(cov_type="cluster", cov_kwds={"groups": t.PatientID})
        print(
            "adj SAC", fit.params.SAC, fit.conf_int().loc["SAC"].values, fit.pvalues.SAC
        )
    if name == "raw":
        a.to_csv("fitness.tsv", sep="\t")
