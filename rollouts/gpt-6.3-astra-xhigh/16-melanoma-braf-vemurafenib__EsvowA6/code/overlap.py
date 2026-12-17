from fetch import D, A
import numpy as np, pandas as pd, csv, gzip

T = A / "tables"


def get(n):
    with gzip.open(D / f"GSE{n}.gz", "rt") as f:
        gt = None
        for l in f:
            if l.startswith("!Sample_title"):
                titles = next(csv.reader([l], delimiter="\t"))[1:]
            if l.startswith("!Sample_characteristics") and "genotype:" in l:
                gt = next(csv.reader([l], delimiter="\t"))[1:]
            if l.startswith("!series_matrix_table_begin"):
                break
        x = pd.read_csv(f, sep="\t", index_col=0, comment="!")
        print(n, x.shape)
        keys = pd.DataFrame({"title": titles, "genotype": gt}, index=x.columns)
        x = x.rank(pct=True)
        return x.sub(x.mean(axis=1), axis=0), keys


x, u = get(99898)
y, v = get(50509)
corr = x.join(y).corr().loc[x.columns, y.columns]
corr.to_csv(T / "biopsy_match.csv")
print("correlation max >0.9", sum(corr.max(axis=1) > 0.9))
for k in u[u.title.str.contains("vemurafenib")].index:
    row = corr.loc[k]
    best = row.idxmax()
    print(
        k,
        u.loc[k, "title"],
        best,
        *v.loc[best].values,
        "first, second",
        row.nlargest(2).values,
        "reciprocal top",
        corr[best].idxmax() == k,
    )
