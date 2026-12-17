from common import *
import csv
from scipy import stats
import itertools


def matrix(name, genes):
    with open(raw / (name + ".csv")) as f:
        r = csv.reader(f)
        h = next(r)
        idx = [j for j, v in enumerate(h) if v.split(" ")[0] in genes]
        return (
            pd.DataFrame(
                [[b[0]] + [b[j] for j in idx] for b in r],
                columns=["ModelID"] + [h[j].split(" ")[0] for j in idx],
            )
            .set_index("ModelID")
            .apply(pd.to_numeric)
        )


cn = matrix(
    "OmicsAbsoluteCNGene", {"EGFR", "SEC61G", "CCT6A", "VOPP1", "LANCL2", "MET", "PSPH"}
)
cn.to_csv(tab / "cn_subset.csv")
ex = matrix("OmicsExpressionProteinCodingGenesTPMLogp1", {"EGFR"})
ge = matrix("CRISPRGeneEffect", {"EGFR"})
a = (
    m.join(cn.EGFR.rename("CN"))
    .join(ex.EGFR.rename("expr"))
    .join(ge.EGFR.rename("Chronos"))
)
for k in ["Avana", "KY"]:
    lib = pd.read_csv(tab / (k + "_line.csv"), index_col=0)
    a = a.join(lib[["effect", "excess", "scaled"]].add_prefix(k + "_"))
x = pd.read_csv(tab / "prism_auc.csv").query("minRep>=2")
s = x.query('drug=="osimertinib" and screen=="MTS010"').set_index("ModelID")
a = a.join(s.AUC.rename("PRISM")).join(
    pd.read_csv(tab / "gdsc_lines.csv").set_index("ModelID").auc.rename("GDSC")
)
a.to_csv(tab / "linked.csv")
a = a[a.primary].copy()
print(
    "primary coverage",
    a.groupby("group")[
        ["CN", "expr", "Chronos", "Avana_effect", "KY_effect", "GDSC", "PRISM"]
    ]
    .count()
    .to_string(),
)
print(
    "individuals",
    a[
        a.mut
        | a.StrippedCellLineName.isin(
            ["NCIH1666", "ETCC016", "NCIH1573", "NCIH322", "NCIH1648", "CORL105"]
        )
    ]
    .drop(
        columns=[
            "PatientID",
            "StrippedCellLineName",
            "OncotreeCode",
            "SangerModelID",
            "EngineeredModel",
            "nmut",
            "primary",
        ]
    )
    .round(3)
    .to_string(),
)
for assay in ["Avana_effect", "KY_effect", "Chronos", "PRISM", "GDSC"]:
    sub = a.dropna(subset=[assay])
    print(assay, summary(sub, assay))
    print(
        "WT vs mutant CN median and range",
        sub.groupby("mut").CN.agg(["count", "median", "min", "max"]).round(2).to_dict(),
    )
    print(
        "WT vs mutant expression median and range",
        sub.groupby("mut")
        .expr.agg(["count", "median", "min", "max"])
        .round(2)
        .to_dict(),
    )
    for label, z in [
        ("CN<=10", sub[sub.CN <= 10]),
        ("exprTopQuartile", sub[sub.expr >= sub.expr.quantile(0.75)]),
        ("L858R", sub[sub.group != "del19"]),
        ("del19", sub[sub.group != "L858R"]),
    ]:
        print(
            label,
            " ".join(
                f"{k} {v:.5g}"
                for k, v in summary(z, assay).items()
                if k in ["n", "wt", "med", "wtmed", "lower", "P"]
            ),
        )
for y, z in itertools.product(
    ["PRISM", "GDSC"], ["Avana_effect", "Avana_excess", "Chronos", "PRISM"]
):
    if y == z:
        continue
    for subset, d in [("all", a), ("WT", a[~a.mut])]:
        b = d[[y, z]].dropna()
        print(y, z, subset, len(b), stats.spearmanr(b[y], b[z]))
for col in ["Avana_effect", "Avana_excess", "Chronos", "PRISM", "GDSC"]:
    b = a.dropna(subset=[col])
    print(
        "leave one carrier out",
        col,
        [round(summary(b.drop(i), col)["delta"], 3) for i in b[b.mut].index],
    )
    print("ties", b[col].duplicated().sum())
# Same-line contrasts between the study drug and an unrelated cytotoxic.
for screen in ["MTS010", "HTS002"]:
    y = x.query("screen==@screen").pivot(index="ModelID", columns="drug", values="AUC")
    z = a.join(y)
    z["diff"] = z.osimertinib - z.paclitaxel
    print("paired vs paclitaxel", screen, summary(z, "diff"))
# Matched genotype controls for which KRAS/EGFR alternative calls were unambiguous.
print(
    "additional out-of-scope model",
    pd.read_csv(tab / "linked.csv")
    .query('StrippedCellLineName=="NCIH1650"')
    .to_string(index=False),
)
