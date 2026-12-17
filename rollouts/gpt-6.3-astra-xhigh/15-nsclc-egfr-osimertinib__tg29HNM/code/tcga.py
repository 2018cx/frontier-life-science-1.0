from fetch import *
import pandas as pd
from scipy.stats import fisher_exact

base = "https://www.cbioportal.org/api/"
for t in ["luad", "lusc"]:
    study = t + "_tcga_pan_can_atlas_2018"
    sl = study + "_sequenced"
    download(t + "_samples.json", base + f"sample-lists/{sl}/sample-ids")
    download(
        t + "_egfr.json",
        base
        + "molecular-profiles/"
        + study
        + "_mutations/mutations?sampleListId="
        + sl
        + "&entrezGeneId=1956&projection=SUMMARY",
    )
    s = json.load(open(raw / (t + "_samples.json")))
    e = pd.read_json(raw / (t + "_egfr.json"))
    print(t, len(s), len(set(a[:12] for a in s)), len(e))
    print(e.columns.tolist())
    print(
        e.loc[
            e.proteinChange.str.contains("del|858|746|747|748|749|750", na=False),
            [
                "sampleId",
                "proteinChange",
                "startPosition",
                "referenceAllele",
                "variantAllele",
                "tumorAltCount",
                "normalAltCount",
            ],
        ].to_string(index=False)
    )
