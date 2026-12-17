#!/usr/bin/env python3
"""Analyze GEO GSE114007 raw bulk cartilage RNA-seq counts.

The workbook separates two sample-name series (Cart_* and numbered samples).
The cohorts are analyzed separately to avoid pooling across a possible batch.
"""
from pathlib import Path
from itertools import combinations
import json

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)
book = pd.ExcelFile(DATA / "GSE114007_raw_counts.xlsx")
groups = {}
for condition in ["Normal", "OA"]:
    df = pd.read_excel(book, sheet_name=condition).set_index("symbol")
    groups[condition] = df

# Match sample names that share the "Cart" or numbered naming convention.
raw = pd.concat(groups, names=["condition"])
sample_meta = []
for condition, df in groups.items():
    for s in df.columns:
        series = "Cart" if "_Cart_" in s else "numbered"
        sample_meta.append((s, condition, series))
sample_meta = pd.DataFrame(sample_meta, columns=["sample", "condition", "series"])

def median_ratio_normalize(matrix):
    """DESeq-style median-of-ratios size factors, excluding any zero gene."""
    a = matrix.to_numpy(dtype=float)
    positive = (a > 0).all(axis=1)
    geom = np.exp(np.log(a[positive]).mean(axis=1))
    sf = np.median(a[positive] / geom[:, None], axis=0)
    return sf / np.exp(np.log(sf).mean())

genes = ["CTSS", "MMP1", "MMP3", "MMP13", "ADAMTS4", "ADAMTS5",
         "ACAN", "COL2A1", "COL10A1", "SOX9", "COMP"]
results = []
sample_out = []
for series in ["Cart", "numbered"]:
    samples = sample_meta.loc[sample_meta.series.eq(series)]
    normal_names = samples.loc[samples.condition.eq("Normal"), "sample"].tolist()
    oa_names = samples.loc[samples.condition.eq("OA"), "sample"].tolist()
    matrix = pd.concat([groups["Normal"][normal_names], groups["OA"][oa_names]], axis=1)
    sf = median_ratio_normalize(matrix)
    norm = matrix.div(sf, axis=1)
    lognorm = np.log2(norm + 0.5)
    condition = np.array(["Normal"] * len(normal_names) + ["OA"] * len(oa_names))
    assert lognorm.columns.tolist() == normal_names + oa_names
    for gene in genes:
        if gene not in lognorm.index:
            continue
        a = lognorm.loc[gene, normal_names].to_numpy()
        b = lognorm.loc[gene, oa_names].to_numpy()
        p = mannwhitneyu(b, a, alternative="two-sided", method="exact").pvalue
        results.append({
            "cohort": series, "gene": gene, "n_normal": len(a), "n_OA": len(b),
            "median_normal_log2norm": float(np.median(a)),
            "median_OA_log2norm": float(np.median(b)),
            "mean_difference_OA_minus_normal_log2norm": float(np.mean(b) - np.mean(a)),
            "median_difference_OA_minus_normal_log2norm": float(np.median(b) - np.median(a)),
            "mann_whitney_exact_p": float(p),
            "normal_values": ";".join(f"{x:.4f}" for x in a),
            "OA_values": ";".join(f"{x:.4f}" for x in b),
        })
    for s in lognorm.columns:
        sample_out.append({"sample": s, "condition": "OA" if s in oa_names else "Normal",
                           "cohort": series, "size_factor": float(sf[list(lognorm.columns).index(s)])})

result_df = pd.DataFrame(results)
result_df.to_csv(OUT / "gse114007_gene_contrasts.csv", index=False, float_format="%.6g")
pd.DataFrame(sample_out).to_csv(OUT / "gse114007_sample_size_factors.csv", index=False, float_format="%.6g")

summary = {
    "n_samples": len(sample_meta),
    "sample_counts": {
        f"{series}_{condition}": int(n)
        for (series, condition), n in sample_meta.groupby(["series", "condition"]).size().items()
    },
    "normalization": "median-of-ratios size factors; log2(size-factor-normalized counts + 0.5)",
    "results": result_df.drop(columns=["normal_values", "OA_values"]).to_dict(orient="records"),
}
(OUT / "gse114007_summary.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
