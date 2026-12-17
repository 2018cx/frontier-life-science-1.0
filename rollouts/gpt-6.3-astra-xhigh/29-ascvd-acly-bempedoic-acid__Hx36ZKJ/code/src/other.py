from get import *
import numpy as np, pandas as pd
from scipy.stats import ttest_ind_from_stats, t

for f in ["ms", "ihc"]:
    s = pd.read_table(R / (f + ".zip"))
    s = s[
        s["Gene name"].isin(
            ["ACLY", "SLC27A2", "SLC27A1", "SLC27A5", "ACSL1", "ALB", "ACTA1"]
        )
    ]
    s.to_csv(O / (f + ".tsv"), sep="\t", index=False)
    print(s.Tissue.unique())
    if f == "ms":
        print(
            s.pivot(
                index=["Gene name", "Tissue"],
                columns="replicate_nr",
                values="Intensity",
            )
            .reset_index()
            .query(
                'Tissue in ["liver","skeletal muscle","kidney","heart muscle","blood vessel"]'
            )
            .to_string(index=False)
        )
    else:
        print(
            s[
                s["Gene name"].isin(["ACLY", "SLC27A2"])
                & s.Tissue.isin(["Liver", "Kidney", "Skeletal muscle", "Heart muscle"])
            ].to_string(index=False)
        )
for n in ["02993406", "02991118"]:
    url = (
        "https://clinicaltrials.gov/api/v2/studies/NCT"
        + n
        + "?fields=OutcomeMeasuresModule,DesignModule"
    )
    j = json.loads(get(url))
    design = j["protocolSection"]["designModule"]
    print(n, design)
    measures = j["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
    raw = [
        {
            k: v
            for k, v in a.items()
            if k
            in [
                "title",
                "unitOfMeasure",
                "timeFrame",
                "denoms",
                "classes",
                "groups",
                "paramType",
                "dispersionType",
            ]
        }
        for a in measures
    ]
    (R / (n + ".json")).write_text(json.dumps(raw, indent=2))
    for a in (raw if n == "02993406" else [raw[6]]):
        ids = sorted(a["groups"], key=lambda g: "Placebo" in g["title"])
        print(a["title"], a["timeFrame"], a["unitOfMeasure"])
        d = {u["groupId"]: int(u["value"]) for u in a["denoms"][0]["counts"]}
        v = {u["groupId"]: u for u in a["classes"][0]["categories"][0]["measurements"]}
        print([(g["title"], d[g["id"]], v[g["id"]]) for g in ids])
        nb, npb = [d[g["id"]] for g in ids]
        b, p = [float(v[g["id"]]["value"]) for g in ids]
        if n == "02993406":
            r = b / nb
            q = p / npb
            z = np.array([-1, 0, 1]) * 1.96
            print(
                "risks",
                r,
                q,
                "RR CI+est",
                np.exp(np.log(r / q) + z * np.sqrt(1 / b - 1 / nb + 1 / p - 1 / npb)),
                "RD CI+est",
                r - q + z * np.sqrt(r * (1 - r) / nb + q * (1 - q) / npb),
            )
        else:
            sb, sp = [float(v[g["id"]]["spread"]) for g in ids]
            u = sb**2 / nb
            w = sp**2 / npb
            df = (u + w) ** 2 / (u * u / (nb - 1) + w * w / (npb - 1))
            print(
                "LDL mg/dL Welch difference",
                b - p,
                b - p + t.ppf([0.025, 0.975], df) * np.sqrt(u + w),
            )
