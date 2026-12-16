#!/usr/bin/env python3
"""Single-gene effects for prespecified IFN/JAK-STAT genes in SEA-AD."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

ROOT = Path("/app")
TABLES = ROOT / "analysis/tables"
genes_test = [
    "TYK2", "JAK1", "STAT1", "STAT2", "IRF9", "ISG15", "MX1", "MX2",
    "OAS1", "OAS2", "OAS3", "IFIT1", "IFIT2", "IFIT3", "IFIT5", "IRF7",
    "BST2", "RSAD2", "IFI44", "IFI44L", "IFI6", "IFI16", "IFI35",
    "CXCL10", "CCL5", "DDX58", "DDX60", "HERC5", "USP18", "XAF1",
    "TRIM22", "PARP9", "PARP14", "ZBP1", "PLSCR1",
]


def run(compartment, adjustment, reference):
    saved = np.load(ROOT / f"analysis/seaad_{compartment}_aggregated.npz")
    counts = saved["counts"].astype(np.float64)
    genes = saved["genes"].astype(str)
    meta = pd.read_csv(TABLES / f"seaad_{compartment}_pair_metadata.csv", index_col=0)
    meta["log_nuclei"] = np.log2(meta["nuclei"] + 1.0)
    model_groups = ["noAD_noTDP", "AD_only", "AD_TDP", "TDP_noAD"]
    keep = meta["group"].isin(model_groups).to_numpy()
    meta = meta.loc[keep].copy()
    counts = counts[keep, :]
    library = counts.sum(axis=1)
    expression = np.log2((counts + 1.0) / library[:, None] * 1e6)
    gene_index = {g: i for i, g in enumerate(genes)}

    groups = meta["group"].astype(pd.CategoricalDtype(
        categories=[reference] + [g for g in model_groups if g != reference]
    ))
    design = pd.get_dummies(groups, prefix="group", drop_first=True, dtype=float)
    cov_names = ["age", "male", "pmi", "log_nuclei", "region", "method"]
    cov_names += [c for c in meta.columns if c.startswith("frac_")][:-1]
    if adjustment == "pathology_adjusted":
        cov_names += ["braak_score", "thal_score", "cerad_score", "apoe4"]
    cov = meta[cov_names].copy()
    for column in ("region", "method"):
        cov = pd.concat(
            [cov.drop(columns=column),
             pd.get_dummies(cov[column], prefix=column, drop_first=True, dtype=float)],
            axis=1,
        )
    design = sm.add_constant(pd.concat([design, cov], axis=1).astype(float))
    term = "group_AD_TDP"

    rows = []
    for gene in genes_test:
        if gene not in gene_index:
            continue
        model = sm.OLS(expression[:, gene_index[gene]], design).fit(
            cov_type="cluster", cov_kwds={"groups": meta["donor"]}
        )
        rows.append({
            "gene": gene,
            "beta_log2_cpm": float(model.params[term]),
            "se_cluster": float(model.bse[term]),
            "p_cluster": float(model.pvalues[term]),
        })
    result = pd.DataFrame(rows)
    result["q_bh"] = multipletests(result["p_cluster"], method="fdr_bh")[1]
    return result.sort_values("p_cluster")


all_results = []
for compartment in ("immune", "l5et"):
    for adjustment in ("technical", "pathology_adjusted"):
        for reference in ("noAD_noTDP", "AD_only"):
            df = run(compartment, adjustment, reference)
            df.insert(0, "reference", reference)
            df.insert(0, "adjustment", adjustment)
            df.insert(0, "compartment", compartment)
            all_results.append(df)
combined = pd.concat(all_results, ignore_index=True)
combined.to_csv(TABLES / "seaad_single_gene_effects.csv", index=False)
for (compartment, adjustment, reference), df in combined.groupby(
    ["compartment", "adjustment", "reference"]
):
    print("\n", compartment, adjustment, reference)
    print(df.head(8)[
        ["gene", "beta_log2_cpm", "se_cluster", "p_cluster", "q_bh"]
    ].to_string(index=False, float_format=lambda x: f"{x:.4g}"))
