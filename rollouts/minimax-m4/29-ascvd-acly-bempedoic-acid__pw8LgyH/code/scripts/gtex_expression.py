"""Tissue expression of ACLY and the bempedoic-acid activating enzyme SLC27A2
(ACSVL1/FATP2) from GTEx v8 per-sample TPM files."""
import gzip
import json
import os

import numpy as np
import pandas as pd

GENES = {
    "ACLY": "ENSG00000131473",
    "SLC27A2": "ENSG00000140284",
    "SLC27A1": "ENSG00000130304",
    "SLC27A3": "ENSG00000143554",
    "SLC27A4": "ENSG00000167114",
    "SLC27A5": "ENSG00000083807",
    "SLC27A6": "ENSG00000113396",
    "FASN": "ENSG00000169710",
    "HMGCR": "ENSG00000113161",
    "PCSK9": "ENSG00000169174",
    "LDLR": "ENSG00000130164",
    "SREBF2": "ENSG00000198911",
    "ACACA": "ENSG00000278540",
    "ACACB": "ENSG00000076555",
}
TISSUES = ["liver", "artery_coronary", "artery_aorta", "muscle_skeletal",
           "kidney_cortex", "whole_blood", "adipose_subcutaneous"]

out = {}
for t in TISSUES:
    path = "/app/analysis/data/gtex_tpm_%s.gct.gz" % t
    if not os.path.exists(path):
        continue
    with gzip.open(path, "rt") as fh:
        fh.readline()
        fh.readline()
        header = fh.readline().rstrip("\n").split("\t")
        # GCT 1.3: id, Name (Ensembl), Description (symbol), then samples
        samples = header[3:]
        for line in fh:
            f = line.rstrip("\n").split("\t")
            gene = f[1]
            base = gene.split(".")[0]
            name = [k for k, v in GENES.items() if v == base]
            if not name:
                continue
            vals = np.array([float(x) if x not in ("", "NA") else np.nan for x in f[3:]])
            out.setdefault(t, {})[name[0]] = {
                "gene_id": gene,
                "n_samples": int(np.sum(~np.isnan(vals))),
                "median_tpm": float(np.nanmedian(vals)),
                "mean_tpm": float(np.nanmean(vals)),
                "max_tpm": float(np.nanmax(vals)),
                "frac_gt1": float(np.nanmean(vals > 1)),
                "frac_gt5": float(np.nanmean(vals > 5)),
                "values": vals.tolist(),
            }
    print(t, "done", flush=True)

with open("/app/analysis/out/gtex_expression.json", "w") as fh:
    json.dump(out, fh)

rows = []
for t, gdict in out.items():
    for g, v in gdict.items():
        rows.append({"tissue": t, "gene": g, "n": v["n_samples"], "median_tpm": round(v["median_tpm"], 3),
                     "mean_tpm": round(v["mean_tpm"], 3), "max_tpm": round(v["max_tpm"], 2),
                     "frac>1": round(v["frac_gt1"], 3), "frac>5": round(v["frac_gt5"], 3)})
df = pd.DataFrame(rows).sort_values(["gene", "tissue"])
df.to_csv("/app/analysis/out/gtex_expression_summary.tsv", sep="\t", index=False)
print(df.to_string(index=False))
