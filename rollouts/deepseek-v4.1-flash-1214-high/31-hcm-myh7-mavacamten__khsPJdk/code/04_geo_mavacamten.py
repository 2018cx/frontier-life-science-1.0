#!/usr/bin/env python3
"""Analyze mavacamten treatment of R502W cMyBP-C (MYBPC3) knock-in mouse hearts.

GSE326720 supplies RSEM gene counts. We use log2 counts per million, nominal
Welch tests for description, and a label-permutation control for the
gene-expression reversal statistic.
"""

import gzip
import itertools
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, ttest_ind

DATA = Path("/app/analysis/data/geo")
OUT = Path("/app/analysis/results")
OUT.mkdir(parents=True, exist_ok=True)

counts = pd.read_csv(DATA / "GSE326720_counts.csv.gz", index_col=0)
wt_cols = [c for c in counts if c.startswith("WT_")]
ki_ctrl_cols = [c for c in counts if c.startswith("KI_") and c.endswith("_CTRL")]
ki_mava_cols = [c for c in counts if c.startswith("KI_") and c.endswith("_MAVA")]
all_ki_cols = ki_ctrl_cols + ki_mava_cols
assert (len(wt_cols), len(ki_ctrl_cols), len(ki_mava_cols)) == (5, 4, 4)

# Map row Ensembl IDs to NCBI symbols using the downloaded Mus musculus gene
# information file.
ensembl_to_symbol = {}
with gzip.open(DATA / "Mus_musculus.gene_info.gz", "rt", errors="replace") as fh:
    header = fh.readline().lstrip("#").rstrip("\n").split("\t")
    symbol_i = header.index("Symbol")
    for line in fh:
        fields = line.rstrip("\n").split("\t")
        for field in fields:
            match = re.search(r"ENSMUSG\d+", field)
            if match:
                ensembl_to_symbol[match.group(0)] = fields[symbol_i]
symbols = pd.Series(
    [ensembl_to_symbol.get(idx, "") for idx in counts.index], index=counts.index
)

# CPM normalization makes library size explicit. Retain genes with at least 10
# counts per million in the mean of at least one group.
cpm = counts.div(counts.sum(axis=0), axis=1) * 1e6
keep = (
    (cpm[wt_cols].mean(axis=1) >= 10)
    | (cpm[ki_ctrl_cols].mean(axis=1) >= 10)
    | (cpm[ki_mava_cols].mean(axis=1) >= 10)
)
cpm = cpm.loc[keep]
logcpm = np.log2(cpm + 1)

wt = logcpm[wt_cols]
ki_all = logcpm[all_ki_cols]
ki_ctrl = logcpm[ki_ctrl_cols]
ki_mava = logcpm[ki_mava_cols]

# Genotype contrast uses all R502W hearts so treatment labels cannot create
# leakage into the selection of genotype-perturbed genes.
genotype_fc = ki_all.mean(axis=1) - wt.mean(axis=1)
genotype_p = pd.Series(
    [
        ttest_ind(ki_all.iloc[i], wt.iloc[i], equal_var=False).pvalue
        for i in range(len(logcpm))
    ],
    index=logcpm.index,
)
treatment_fc = ki_mava.mean(axis=1) - ki_ctrl.mean(axis=1)

rho, spearman_p = spearmanr(genotype_fc.to_numpy(), treatment_fc.to_numpy())

up = (genotype_fc >= 0.5) & (genotype_p < 0.05)
down = (genotype_fc <= -0.5) & (genotype_p < 0.05)
selected = up | down

# Exact permutation of the 4 treated labels among the 8 R502W samples. The
# signed reversal component is -sign(genotype_fc) * treatment_fc. Positive
# values mean treatment moves the genotype-associated gene in the WT direction.
ki_matrix = ki_all.to_numpy()
selected_arr = selected.to_numpy()
genotype_arr = genotype_fc.to_numpy()
sign_genotype = np.sign(genotype_arr)
obs_mava = ki_mava.mean(axis=1).to_numpy()
obs_ctrl = ki_ctrl.mean(axis=1).to_numpy()
obs_reversal = -sign_genotype[selected_arr] * (obs_mava - obs_ctrl)[selected_arr]

null_rhos = []
null_reversal = []
permutations = []
for chosen in itertools.combinations(range(8), 4):
    chosen = np.array(chosen)
    other = np.array([i for i in range(8) if i not in chosen])
    response = ki_matrix[:, chosen].mean(axis=1) - ki_matrix[:, other].mean(axis=1)
    null_rhos.append(spearmanr(genotype_arr, response).statistic)
    null_reversal.append((-sign_genotype[selected_arr] * response[selected_arr]).mean())
    permutations.append(chosen)

empirical_corr_p = (1 + sum(x <= rho for x in null_rhos)) / (1 + len(null_rhos))
empirical_reversal_p = (
    1 + sum(x >= obs_reversal.mean() for x in null_reversal)
) / (1 + len(null_reversal))

results = pd.DataFrame(
    {
        "symbol": symbols.loc[logcpm.index].values,
        "genotype_log2fc_all_R502W_vs_WT": genotype_fc.values,
        "genotype_welch_p": genotype_p.values,
        "mavacamten_log2fc_vs_R502W_ctrl": treatment_fc.values,
        "wt_direction_mavacamten_reversal_component": (
            -np.sign(genotype_fc.values) * treatment_fc.values
        ),
    },
    index=logcpm.index,
)
results = results.sort_values(
    results.columns[1], key=lambda s: s.abs(), ascending=False
)
results.to_csv(OUT / "geo_gse326720_gene_effects.tsv", sep="\t", index_label="ensembl_id")

markers = ["Myh7", "Myh6", "Nppa", "Nppb", "Acta1", "Col1a1", "Col3a1", "Fn1"]
marker_rows = []
for gene in markers:
    hit = results[results["symbol"] == gene]
    if len(hit):
        marker_rows.append(
            {
                "symbol": gene,
                **{
                    k: float(v)
                    for k, v in hit.iloc[0].items()
                    if k != "symbol"
                },
            }
        )

summary = {
    "series": "GSE326720",
    "samples": {
        "WT_control": len(wt_cols),
        "R502W_control": len(ki_ctrl_cols),
        "R502W_mavacamten_2.5_mg_kg_day": len(ki_mava_cols),
    },
    "input_gene_rows": int(counts.shape[0]),
    "genes_retained_at_10_mean_cpm": int(logcpm.shape[0]),
    "library_sizes_raw_counts": {
        k: int(v) for k, v in counts.sum(axis=0).items()
    },
    "genotype_associated_genes_abs_log2fc_ge_0.5_nominal_p_lt_0.05": int(selected.sum()),
    "genotype_up": int(up.sum()),
    "genotype_down": int(down.sum()),
    "treatment_moves_genotype_up_genes_down": int((treatment_fc[up] < 0).sum()),
    "treatment_moves_genotype_down_genes_up": int((treatment_fc[down] > 0).sum()),
    "median_treatment_log2fc_up_genes": float(treatment_fc[up].median()),
    "median_treatment_log2fc_down_genes": float(treatment_fc[down].median()),
    "spearman_all_retained_genes": {
        "rho": float(rho),
        "asymptotic_p_not_used_for_inference": float(spearman_p),
    },
    "exact_label_permutation": {
        "unique_4_of_8_assignments": len(permutations),
        "observed_mean_signed_reversal": float(obs_reversal.mean()),
        "empirical_one_sided_p_for_reversal": float(empirical_reversal_p),
        "empirical_one_sided_p_for_negative_spearman": float(empirical_corr_p),
        "null_reversal_min_median_max": [
            float(np.min(null_reversal)),
            float(np.median(null_reversal)),
            float(np.max(null_reversal)),
        ],
    },
    "cardiac_and_fibrosis_markers": marker_rows,
    "limits": [
        "R502W is a human MYBPC3/cMyBP-C variant model, not a MYH7 mutation; it tests a different HCM genetic mechanism.",
        "Welch p values are nominal and the two genotype groups have only five and eight mice.",
        "Transcriptional rescue does not measure myosin ATPase directly and does not prove that each human HCM variant responds.",
    ],
}
(OUT / "geo_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
