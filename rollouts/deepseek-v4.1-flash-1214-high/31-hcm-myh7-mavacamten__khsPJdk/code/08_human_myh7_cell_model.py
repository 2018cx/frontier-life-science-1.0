#!/usr/bin/env python3
"""Analyze GSE332763 human iPSC cardiomyocytes carrying MYH7 p.Arg663His."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind

DATA = Path("/app/analysis/data/geo")
OUT = Path("/app/analysis/results")

counts = pd.read_csv(DATA / "GSE332763_counts.csv.gz", index_col=0, encoding="utf-8-sig")
healthy_cols = [c for c in counts if c.startswith("CM_31_3_")]
myh7_cols = [c for c in counts if "MYH7R663H" in c]
braf_cols = [c for c in counts if "BRAFT599R" in c]
assert (len(healthy_cols), len(myh7_cols), len(braf_cols)) == (5, 5, 5)

cpm = counts.div(counts.sum(axis=0), axis=1) * 1e6
keep = (cpm[healthy_cols].mean(axis=1) >= 10) | (cpm[myh7_cols].mean(axis=1) >= 10)
logcpm = np.log2(cpm.loc[keep] + 1)

h = logcpm[healthy_cols]
m = logcpm[myh7_cols]
fc = m.mean(axis=1) - h.mean(axis=1)
p = pd.Series(
    [
        ttest_ind(m.iloc[i], h.iloc[i], equal_var=False).pvalue
        for i in range(len(logcpm))
    ],
    index=logcpm.index,
)

# Benjamini-Hochberg adjustment.
order = np.argsort(p.to_numpy())
ranked_p = p.to_numpy()[order]
adjusted = ranked_p * len(ranked_p) / np.arange(1, len(ranked_p) + 1)
adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
q = pd.Series(index=logcpm.index, dtype=float)
q.iloc[order] = np.minimum(adjusted, 1)

results = pd.DataFrame(
    {
        "MYH7_R663H_log2fc_vs_healthy": fc,
        "welch_p": p,
        "BH_q": q,
    }
)
results = results.sort_values("BH_q")
results.to_csv(OUT / "geo_gse332763_myh7_effects.tsv", sep="\t", index_label="gene")

markers = {}
for gene in ["MYH7", "MYH6", "NPPA", "NPPB", "ACTA1", "COL1A1", "MYBPC3"]:
    if gene in results.index:
        markers[gene] = {
            k: float(v) for k, v in results.loc[gene].items()
        }

summary = {
    "series": "GSE332763",
    "samples": {
        "healthy_cell_line_SKiPSC31_3": len(healthy_cols),
        "MYH7_p_Arg663His": len(myh7_cols),
        "BRAF_p_Thr599Arg_control_mutant_not_analyzed_here": len(braf_cols),
    },
    "input_gene_rows": int(counts.shape[0]),
    "genes_retained_at_10_mean_cpm": int(logcpm.shape[0]),
    "nominal_abs_log2fc_ge_0.5_p_lt_0.05": int(((fc.abs() >= 0.5) & (p < 0.05)).sum()),
    "BH_q_lt_0.05": int((q < 0.05).sum()),
    "top_BH_gene": {
        "gene": results.index[0],
        **{k: float(v) for k, v in results.iloc[0].items()},
    },
    "cardiac_markers": markers,
    "limits": [
        "The GEO metadata identify a distinct healthy cell line (SKiPSC-31.3); the healthy and MYH7 R663H lines are not described as the same isogenic line in this matrix.",
        "The comparison has five wells per genotype and thousands of nominal tests; only one gene passes BH correction.",
        "This experiment contains no mavacamten arm, so it informs genotype-associated transcriptional differences only.",
    ],
}
(OUT / "geo_myh7_cell_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
