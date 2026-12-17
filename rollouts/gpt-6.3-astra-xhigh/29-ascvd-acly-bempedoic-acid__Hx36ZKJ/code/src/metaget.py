from get import *
from collections import Counter

base = "https://www.metabolomicsworkbench.org/rest/study/study_id/"


def download(x):
    k, t = x
    p = R / ("mw_" + ("" if k == "ST003376" else k + "_") + t + ".json")
    j = json.loads(get(base + k + "/" + t, p))
    if t == "factors":
        print(
            k,
            "factors",
            Counter((u["sample_source"], u["factors"]) for u in j.values()).most_common(
                7
            ),
        )
    if t == "metabolites":
        print(
            k,
            "analytes",
            len(j),
            Counter(u["analysis_id"] for u in j.values()),
            [
                u["metabolite_name"]
                for u in j.values()
                if any(
                    term in u["metabolite_name"].lower()
                    for term in [
                        "bemp",
                        "1002",
                        "coa",
                        "cholesterol",
                        "citrate",
                        "coenzyme",
                    ]
                )
            ][:20],
        )


if __name__ == "__main__":
    jobs(
        download,
        [(k, t) for k in ["ST003376"] for t in ["metabolites", "factors", "data"]],
        4,
    )
