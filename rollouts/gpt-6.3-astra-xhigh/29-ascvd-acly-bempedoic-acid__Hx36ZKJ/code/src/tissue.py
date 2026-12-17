from get import *
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu

rng = np.random.default_rng(510)
rows = []
res = []
for f in sorted(R.glob("*.tpm.json")):
    a = json.loads(f.read_bytes())["data"]
    d = {v["tissueSiteDetailId"]: np.array(v["data"]) for v in a}
    g = a[0]["geneSymbol"]
    assert all(v["unit"] == "TPM" for v in a)
    for t, x in d.items():
        rows.append(
            [
                g,
                t,
                len(x),
                *np.quantile(x, [0.25, 0.5, 0.75]),
                np.mean(x >= 1),
                np.mean(x > 0),
            ]
        )
    l = d["Liver"]
    m = d["Muscle_Skeletal"]
    r = mannwhitneyu(l, m).statistic / (len(l) * len(m))

    def boot(x):
        return np.median(rng.choice(x, (3000, len(x))), axis=1)

    # marginal, not paired CI
    res.append(
        [
            g,
            r,
            *np.quantile(boot(l), [0.025, 0.975]),
            *np.quantile(boot(m), [0.025, 0.975]),
            (np.median(l) + 0.1) / (np.median(m) + 0.1),
        ]
    )
a = pd.DataFrame(
    rows, columns=["gene", "tissue", "N", "Q1", "median", "Q3", "frac_ge1", "frac_gt0"]
)
a["rank"] = a.groupby("gene")["median"].rank(ascending=False, method="min")
a.to_csv(O / "tissue.tsv", sep="\t", index=False)
print(
    a.query(
        'tissue in ["Liver","Muscle_Skeletal"] or (gene in ["ACLY","SLC27A2"] and (rank<=5 or tissue in ["Artery_Coronary","Artery_Aorta","Heart_Left_Ventricle","Adipose_Subcutaneous"]))'
    )
    .round(5)
    .to_string(index=False)
)
print(
    pd.DataFrame(
        res,
        columns=[
            "gene",
            "PrL>M_half_ties",
            "Llow",
            "Lhigh",
            "Mlow",
            "Mhigh",
            "plus0.1ratio",
        ],
    )
    .round(6)
    .to_string(index=False)
)
