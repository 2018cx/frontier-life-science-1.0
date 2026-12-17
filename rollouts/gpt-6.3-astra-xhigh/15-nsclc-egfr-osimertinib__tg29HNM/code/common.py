from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

raw = Path("/app/data/raw")
tab = Path("/app/analysis/tables")
models = pd.read_csv(tab / "models.csv", index_col="ModelID")
v = pd.read_csv(tab / "lung_calls.csv")
e = v[v.HugoSymbol == "EGFR"]
m = models
m["group"] = "WT"
m.loc[m.index.isin(e.ModelID), "group"] = "other"
m.loc[
    m.index.isin(e.query('Exon=="19/28" and VariantInfo=="inframe_deletion"').ModelID),
    "group",
] = "del19"
m.loc[m.index.isin(e[e.ProteinChange.eq("p.L858R")].ModelID), "group"] = "L858R"
m.loc[m.nmut.isna(), "group"] = "no_data"
m["mut"] = m.group.isin(["del19", "L858R"])
m["primary"] = (
    (m.OncotreeCode == "LUAD")
    & m.group.isin(["del19", "L858R", "WT"])
    & m.EngineeredModel.isna()
)
m["KRASmut"] = m.index.isin(
    v[
        (v.HugoSymbol == "KRAS")
        & v.ProteinChange.str.match(r"p\.(G12|G13|Q61|A146)", na=False)
    ].ModelID
)


def compare(x, y):
    a = np.array(x, float)
    b = np.array(y, float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    if not len(a) or not len(b):
        return {}
    test = stats.mannwhitneyu(a, b, alternative="two-sided", method="exact")
    return dict(
        n=len(a),
        wt=len(b),
        med=np.median(a),
        wtmed=np.median(b),
        delta=np.median(a) - np.median(b),
        meanDiff=a.mean() - b.mean(),
        lower=1 - test.statistic / (len(a) * len(b)),
        P=test.pvalue,
        minwt=b.min(),
        maxwt=b.max(),
    )


def summary(df, col, mask=None):
    x = df[df.primary].dropna(subset=[col])
    x = x if mask is None else x.loc[mask.reindex(x.index)]
    assert x.PatientID.is_unique
    return compare(x[x.mut][col], x[~x.mut][col])


if __name__ == "__main__":
    print(m[m.OncotreeCode == "LUAD"].groupby(["group", "primary"]).size())
    print(m[m.mut].to_string())
    m.to_csv(tab / "cohort.csv")
