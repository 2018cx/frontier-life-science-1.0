from common import *
import csv

ids = set(m[m.primary].index)
entries = []
with open(raw / "OmicsAbsoluteCNGene.csv") as fh:
    r = csv.reader(fh)
    columns = next(r)[1:]
    for row in r:
        if row[0] in ids:
            entries.append((row[0], row[1:]))
cn = pd.DataFrame(dict(entries), index=columns).replace("", np.nan).astype(float)
neg = set(pd.read_csv(raw / "AchillesNonessentialControls.csv").Gene)
rows = []
for lib in ["Avana", "KY"]:
    D = pd.read_csv(tab / (lib + "_genes.csv.gz"), index_col=0)
    D = D.loc[D.index.intersection(cn.index), D.columns.intersection(cn.columns)]
    for col, v in D.items():
        n = cn.at["EGFR (1956)", col]
        mask = (cn.loc[v.index, col] - n).abs() <= 0.51
        mask.loc["EGFR (1956)"] = False
        ctrl = v.loc[mask & v.index.isin(neg)].dropna()
        allgenes = v.loc[mask].dropna()
        rows.append(
            dict(
                lib=lib,
                ModelID=col,
                CN=n,
                EGFR=v["EGFR (1956)"],
                matched=len(ctrl),
                med=ctrl.median(),
                diff=v["EGFR (1956)"] - ctrl.median(),
                ngene=len(allgenes),
                allmed=allgenes.median(),
                allDiff=v["EGFR (1956)"] - allgenes.median(),
                nLower=(allgenes < v["EGFR (1956)"]).sum(),
            )
        )
a = pd.DataFrame(rows).set_index("ModelID").join(m)
a.to_csv(tab / "matchedCN.csv")
print(
    a[a.mut][
        [
            "lib",
            "CellLineName",
            "CN",
            "EGFR",
            "matched",
            "med",
            "diff",
            "ngene",
            "allmed",
            "allDiff",
            "nLower",
        ]
    ]
    .round(3)
    .to_string()
)
for lib, z in a.groupby("lib"):
    print(lib, ">=10 nonessential same CN", summary(z[z.matched >= 10], "diff"))
    print(lib, ">=100 genes same CN", summary(z[z.ngene >= 100], "allDiff"))
