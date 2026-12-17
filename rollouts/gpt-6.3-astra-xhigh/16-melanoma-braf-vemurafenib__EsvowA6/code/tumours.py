from fetch import D, A
import numpy as np, pandas as pd, json
from scipy.stats import fisher_exact, hypergeom
from statsmodels.stats.proportion import proportion_confint, confint_proportions_2indep

T = A / "tables"
read = lambda s: json.load(open(D / (s + ".json")))
x = (
    pd.read_json(D / "skcm_clin.json")
    .pivot(index="sampleId", columns="clinicalAttributeId", values="value")
    .loc[read("skcm2")["sampleIds"]]
)
print("specimens", len(x))
full = x.index
x = x.sort_index()
x = x[~x.index.str[:12].duplicated()]
assert x.index.str[:12].is_unique and x.ONCOTREE_CODE.eq("SKCM").all()
print("SKCM", x.shape, x.SAMPLE_TYPE.value_counts().to_dict())
for g in ["BRAF", "NRAS", "TP53", "TTN", "NF1"]:
    y = pd.DataFrame(read("skcm_" + g))
    assert set(y.sampleId) <= set(full)
    y = y[y.sampleId.isin(x.index)]
    x[g] = x.index.isin(y.sampleId)
    if g == "NRAS":
        x["NrasHot"] = x.index.isin(
            y[y.proteinChange.str.match("^(G12|G13|Q61)[A-Z]$", na=False)].sampleId
        )
    if g == "BRAF":
        print(y.proteinChange.value_counts().head(10))
        z = y[y.proteinChange == "V600E"].set_index("sampleId")
        assert z.index.is_unique
        x["V600E"] = x.index.isin(z.index)
        print(
            z.groupby(
                [
                    "chr",
                    "startPosition",
                    "referenceAllele",
                    "variantAllele",
                    "ncbiBuild",
                ]
            ).size()
        )
        print("any BRAF", x.BRAF.sum())
        print(
            "V600E",
            len(z),
            len(x),
            len(z) / len(x),
            proportion_confint(len(z), len(x), method="wilson"),
        )
        print(pd.crosstab(x.SAMPLE_TYPE, x.V600E))
        for s in ["tumor", "normal"]:
            alt = z[s + "AltCount"]
            dp = alt + z[s + "RefCount"]
            x[s + "DP"] = dp
            x[s + "Alt"] = alt
            print(
                s,
                "median DP,ALT,VAF; VAF IQR, number of alt+, missing",
                dp.median(),
                alt.median(),
                (alt / dp).median(),
                (alt / dp).quantile([0.25, 0.75]).values,
                (alt > 0).sum(),
                alt.isna().sum(),
            )
        print(
            "basic read filter Talt>=5 Ndp>=10 Nalt=0",
            ((x.tumorAlt >= 5) & (x.normalDP >= 10) & (x.normalAlt == 0)).sum(),
        )
        y.to_csv(T / "TCGA_BRAF_calls.csv", index=False)
x["burden"] = pd.to_numeric(x.MUTATION_COUNT)
print("missing burden", x.burden.isna().sum())
x["stratum"] = pd.qcut(x.burden, 5, labels=False).astype(str) + "_" + x.SAMPLE_TYPE
for gene in ["NrasHot", "TP53", "TTN", "NF1"]:
    table = pd.crosstab(x.V600E, x[gene])
    print(
        "V600E x",
        gene,
        table.values.tolist(),
        "unadjusted Fisher two-sided",
        fisher_exact(table),
    )
    # chance overlap conditional on both margins per stratum; distribution of sum via convolution
    dist = np.ones(1)
    obs = (x.V600E & x[gene]).sum()
    for _, sub in x.groupby("stratum"):
        N, k, m = len(sub), sub.V600E.sum(), sub[gene].sum()
        dist = np.convolve(dist, hypergeom.pmf(np.arange(min(k, m) + 1), N, k, m))
    print(
        "stratified expected, observed, lower tail P",
        dist @ np.arange(len(dist)),
        obs,
        dist[: obs + 1].sum(),
    )
x.to_csv(T / "tcga.csv")
for cohort in ["uvm", "luad", "thca"]:
    ss = set(
        {
            s[:12]: s
            for s in sorted(read(cohort + "_samples")["sampleIds"], reverse=True)
        }.values()
    )
    cases = set(
        t["sampleId"]
        for t in read(cohort + "_BRAF")
        if t.get("proteinChange") == "V600E" and t["sampleId"] in ss
    )
    assert cases <= ss
    print(
        cohort,
        len(cases),
        len(ss),
        fisher_exact([[len(z), len(x) - len(z)], [len(cases), len(ss) - len(cases)]]),
    )
trial = read("NCT01006980")
print(trial["protocolSection"]["designModule"])
print(
    read("trialelig")["protocolSection"]["eligibilityModule"][
        "eligibilityCriteria"
    ].split("Exclusion")[0]
)
o = trial["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"][2]
print(o["description"], o["populationDescription"])
print(o["groups"])
print([i["title"] for i in o["classes"]])
cols = {a["id"]: a["title"] for a in o["groups"]}
counts = pd.DataFrame(
    {
        c["title"]: {
            cols[t["groupId"]]: int(t["value"])
            for t in c["categories"][0]["measurements"]
        }
        for c in o["classes"]
    }
).loc[["Vemurafenib", "Dacarbazine"]]
print(counts)
counts.to_csv(T / "trial.csv")
a, b = counts.Responders
n, m = counts.sum(axis=1)
print(
    a / n,
    b / m,
    "RD Newcombe",
    a / n - b / m,
    confint_proportions_2indep(a, n, b, m, method="newcomb", compare="diff"),
    "RR log",
    a / n / (b / m),
    confint_proportions_2indep(a, n, b, m, method="log", compare="ratio"),
    fisher_exact(counts),
)
print(
    "biomarker fields",
    read("NCT00405587")["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"][
        34
    ],
)
