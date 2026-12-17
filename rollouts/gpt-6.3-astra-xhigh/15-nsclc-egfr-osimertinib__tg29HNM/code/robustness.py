from common import *
from itertools import combinations
import math

s = pd.read_csv(tab / "linked.csv", index_col=0)
s = s[s.primary]
print("unique primary patients", s.PatientID.nunique())
rng = np.random.default_rng(45012)
for col in [
    "Avana_effect",
    "Avana_excess",
    "Avana_scaled",
    "KY_effect",
    "PRISM",
    "GDSC",
    "Chronos",
]:
    u = s.dropna(subset=[col])
    c = u.loc[u.mut, col].to_numpy()
    w = u.loc[~u.mut, col].to_numpy()
    a = stats.mannwhitneyu(c, w, method="exact")
    print(col, "U", a.statistic, "of", len(c) * len(w), "p", a.pvalue)
    # Shift interval by exact inversion of the Wilcoxon rank sum statistic, unpaired, no ties.
    k = len(c)
    N = len(c) + len(w)
    pdf = np.zeros(k * (N - k) + 1)
    for idx in combinations(range(N), k):
        pdf[sum(idx) - k * (k - 1) // 2] += 1
    cdf = pdf.cumsum() / pdf.sum()
    lo = np.searchsorted(cdf, 0.025, side="right")
    diff = np.sort((c[:, None] - w).ravel())
    print(
        "Hodges-Lehmann",
        np.median(diff),
        "exact >=95% shift CI",
        diff[lo - 1] if lo else "-inf",
        diff[-lo] if lo else "inf",
        "coverage",
        1 - 2 * cdf[lo - 1] if lo else 1,
    )
    if col in ["Avana_effect", "KY_effect"]:
        z = pd.read_csv(tab / (col.split("_")[0] + "_line.csv"), index_col=0).query(
            "primary"
        )
        guides = z.columns[z.columns.str.fullmatch("[ACGT]{19,20}")]
        print("n guides and lines", len(guides), len(z))
        print(
            "per-guide LOO",
            [
                (
                    g,
                    round(
                        compare(
                            z.loc[z.mut, guides.drop(g)].median(axis=1),
                            z.loc[~z.mut, guides.drop(g)].median(axis=1),
                        )["delta"],
                        3,
                    ),
                )
                for g in guides
            ],
        )
        q = pd.read_csv(tab / (col.split("_")[0] + "_reps.csv"))
        print("nrep", q[q.ModelID.isin(z[z.mut].index)].shape[0])
        print(
            "all guide by replicate negative?",
            (q.loc[q.ModelID.isin(z[z.mut].index), guides] < 0).all().all(),
        )
# How selective is the association of drug response with gene effects?
X = pd.read_csv(tab / "Avana_genes.csv.gz", index_col=0).T
drug = (
    pd.read_csv(tab / "prism_auc.csv")
    .query('screen=="MTS010" and minRep>=2')
    .pivot(index="ModelID", columns="drug", values="AUC")
)
s = s.join(drug.paclitaxel)
print(
    "PC-14, PC-9", s.loc[["ACH-000030", "ACH-000779"], ["PatientID", "GDSC", "PRISM"]]
)
for c in ["PRISM", "GDSC", "paclitaxel"]:
    z = s.dropna(subset=[c])
    x = X.loc[X.index.intersection(z.index)].dropna(axis=1)
    z = z.loc[x.index]
    rho = x.rank().corrwith(z[c].rank()).dropna()
    rho.to_csv(tab / ("correlation_" + c + ".csv"))
    print(
        c,
        len(x),
        "EGFR Spearman",
        rho.at["EGFR (1956)"],
        "rank",
        rho.rank(ascending=False).at["EGFR (1956)"],
        "of",
        len(rho),
        "KRAS",
        rho.at["KRAS (3845)"],
    )
    print(rho.nlargest(4))
# Test non-differential drug sensitivity in separate sets, comparing the same cells.
for screen in ["MTS010", "HTS002"]:
    x = pd.read_csv(tab / "prism_auc.csv").query(
        'screen==@screen and drug=="osimertinib" and primary and minRep>=2'
    )
    print(
        "PRISM",
        screen,
        "plate replicates",
        x.minRep.value_counts().to_dict(),
        "separation at v4",
        x[x.mut].v4.max(),
        x[~x.mut].v4.min(),
    )
