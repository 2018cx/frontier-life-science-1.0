from common import *
import json
from scipy.stats.contingency import odds_ratio

rows = []
for t in ["luad", "lusc"]:
    s = json.load(open(raw / (t + "_samples.json")))
    e = pd.read_json(raw / (t + "_egfr.json"))
    assert set(e.sampleId) <= set(s) and len(set(i[:12] for i in s)) == len(s)
    assert (e.entrezGeneId == 1956).all()
    d = (e.proteinChange.str.match("^(E746|L747)_.*del")) & (
        e.mutationType == "In_Frame_Del"
    )
    l = e.proteinChange.eq("L858R")
    canonical = e.proteinChange.eq("E746_A750del")
    assert (e.loc[l, "referenceAllele"] == "T").all() and (
        e.loc[l, "variantAllele"] == "G"
    ).all()
    h = e[d | l]
    print(
        t,
        "sites",
        h.proteinChange.value_counts().to_dict(),
        "normal alt",
        h.normalAltCount.value_counts().to_dict(),
        "min ref depth",
        h.normalRefCount.min(),
        "min tumor alt",
        h.tumorAltCount.min(),
    )
    print(
        "recurrence",
        h.groupby(["referenceAllele", "variantAllele", "proteinChange"]).size(),
    )
    h.to_csv(tab / (t + "_sites.csv"), index=False)
    for grp, mask in [
        ("L858R", l),
        ("del19", d),
        ("either", d | l),
        ("canonical", canonical | l),
        (
            "matched_read_filter",
            (d | l)
            & (e.normalAltCount == 0)
            & (e.tumorAltCount >= 5)
            & (e.normalRefCount >= 10),
        ),
    ]:
        n = e[mask].patientId.nunique()
        rows.append(dict(tumor=t, grp=grp, n=n, N=len(s), pct=100 * n / len(s)))
df = pd.DataFrame(rows)
df.to_csv(tab / "tumors.csv", index=False)
print(df.to_string(index=False))
for g, part in df.groupby("grp"):
    a = part[["n", "N"]].to_numpy()
    a[:, 1] -= a[:, 0]
    print(g, stats.fisher_exact(a), odds_ratio(a).confidence_interval())
for a in "acd":
    x = pd.read_csv(raw / ("label" + a + ".csv"), usecols=[3, 5, 6, 7, 8, 9])
    x["mean"] = x.iloc[:, 1:4].mean(axis=1)
    print(a, "E746_A750 records", x.hgvs_pro.str.contains("Glu746_Ala750").sum())
    syn = x[x.hgvs_pro.str.startswith("EGFR:") & x.hgvs_pro.str.endswith("=")][
        "mean"
    ].dropna()
    print("synonymous", len(syn), syn.quantile([0.025, 0.5, 0.975]).to_list())
    print(
        x[x.hgvs_pro.isin(["EGFR:p.Leu858Arg", "EGFR:p.Lys745Met"])]
        .round(4)
        .to_string(index=False)
    )
    print(
        "n syn>=L858R", sum(syn >= x[x.hgvs_pro.eq("EGFR:p.Leu858Arg")]["mean"].iloc[0])
    )
