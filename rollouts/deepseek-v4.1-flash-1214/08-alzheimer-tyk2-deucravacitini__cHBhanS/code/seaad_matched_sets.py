#!/usr/bin/env python3
"""Calibrate SEA-AD pathway effects against expression-matched gene sets."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

ROOT = Path("/app")
TABLES = ROOT / "analysis/tables"
SEED = 20261216
RNG = np.random.default_rng(SEED)

panels = {
    "ISG": [
        "ISG15", "MX1", "MX2", "OAS1", "OAS2", "OAS3", "IFIT1", "IFIT2",
        "IFIT3", "IFIT5", "IFITM1", "IFITM3", "IRF7", "BST2", "RSAD2",
        "IFI44", "IFI44L", "IFI6", "IFI16", "IFI35", "CXCL10", "CCL5",
        "DDX58", "DDX60", "HERC5", "HERC6", "USP18", "XAF1", "TRIM22",
        "TRIM56", "SAMD9L", "PARP9", "PARP12", "PARP14", "ZBP1", "PLSCR1",
    ],
    "NFkB": [
        "IL1B", "TNF", "IL6", "CXCL8", "NFKBIA", "NFKB1", "RELA", "NLRP3",
        "CCL2", "CCL3", "CCL4", "C1QA", "C1QB", "C1QC", "CD68", "TYROBP",
        "TREM2", "APOE", "AXL", "SPP1", "GPNMB", "ITGAM",
    ],
}
all_panel_genes = set().union(*map(set, panels.values()))


def design_matrix(meta, adjustment, reference):
    groups = meta["group"].astype(pd.CategoricalDtype(
        categories=[reference] + [
            g for g in ["noAD_noTDP", "AD_only", "AD_TDP", "TDP_noAD"]
            if g != reference
        ]
    ))
    group_dummies = pd.get_dummies(
        groups, prefix="group", drop_first=True, dtype=float
    )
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
    design = sm.add_constant(pd.concat([group_dummies, cov], axis=1).astype(float))
    return design


def calibration(counts_path, metadata_path, score_results):
    saved = np.load(counts_path, allow_pickle=False)
    counts = saved["counts"].astype(np.float64)
    genes = saved["genes"].astype(str)
    meta = pd.read_csv(metadata_path, index_col=0)
    meta["log_nuclei"] = np.log2(meta["nuclei"] + 1.0)
    model_groups = ["noAD_noTDP", "AD_only", "AD_TDP", "TDP_noAD"]
    keep = meta["group"].isin(model_groups).to_numpy()
    meta = meta.loc[keep].copy()
    counts = counts[keep, :]
    gene_index = {g: i for i, g in enumerate(genes)}
    library = counts.sum(axis=1)
    expression = np.log2((counts + 1.0) / library[:, None] * 1e6)
    mean_expression = expression.mean(axis=0)
    variance = expression.var(axis=0)

    background_candidates = np.where(
        (mean_expression > 0.25) & (variance > 1e-6)
        & ~np.isin(genes, list(all_panel_genes))
    )[0]
    quantile_edges = np.quantile(
        mean_expression[background_candidates], np.linspace(0, 1, 11)
    )
    quantile_edges[-1] += 1e-8
    background_bins = np.digitize(mean_expression, quantile_edges) - 1

    output = {}
    for panel_name, members in panels.items():
        observed_indices = np.array([gene_index[g] for g in members])
        observed_means = mean_expression[observed_indices]
        required = np.bincount(
            np.clip(np.digitize(observed_means, quantile_edges) - 1, 0, 9),
            minlength=10,
        )
        by_bin = [
            background_candidates[background_bins[background_candidates] == b]
            for b in range(10)
        ]
        if any(required[b] > len(by_bin[b]) for b in range(10)):
            raise RuntimeError(f"Insufficient matched genes for {panel_name}")
        observed_score = expression[:, observed_indices].mean(axis=1)

        random_scores = np.zeros((20_000, len(meta)), dtype=np.float32)
        for replicate in range(random_scores.shape[0]):
            chosen = np.concatenate([
                RNG.choice(by_bin[b], size=required[b], replace=False)
                for b in range(10) if required[b]
            ])
            random_scores[replicate, :] = expression[:, chosen].mean(axis=1)

        output[panel_name] = {}
        for adjustment in ("technical", "pathology_adjusted"):
            for reference in ("noAD_noTDP", "AD_only"):
                design = design_matrix(meta, adjustment, reference)
                design_values = design.to_numpy()
                target = np.zeros(design_values.shape[1])
                target[design.columns.get_loc("group_AD_TDP")] = 1.0
                # Linear functional for beta_j: X (X'X)^-1 e_j.
                projection = np.linalg.lstsq(
                    design_values.T @ design_values, target, rcond=None
                )[0]
                coefficient = design_values @ projection
                observed_beta = float(coefficient @ observed_score)
                null_betas = random_scores.astype(np.float64) @ coefficient
                empirical_p = (
                    1 + np.sum(np.abs(null_betas) >= abs(observed_beta))
                ) / (len(null_betas) + 1)
                output[panel_name][adjustment + "__vs_" + reference] = {
                    "observed_beta": observed_beta,
                    "matched_set_empirical_two_sided_p": float(empirical_p),
                    "null_median": float(np.median(null_betas)),
                    "null_sd": float(np.std(null_betas)),
                    "percentile_abs_beta": float(
                        np.mean(np.abs(null_betas) < abs(observed_beta))
                    ),
                    "n_replicates": int(len(null_betas)),
                }
    return output


for compartment in ("immune", "l5et"):
    result = calibration(
        ROOT / f"analysis/seaad_{compartment}_aggregated.npz",
        TABLES / f"seaad_{compartment}_pair_metadata.csv",
        TABLES / f"seaad_{compartment}_panel_results.json",
    )
    with open(TABLES / f"seaad_{compartment}_matched_set_results.json", "w") as handle:
        json.dump(result, handle, indent=2)
    print("\n", compartment)
    for panel, comparisons in result.items():
        for contrast, values in comparisons.items():
            print(
                panel, contrast,
                f"beta={values['observed_beta']:.4f}",
                f"matched_p={values['matched_set_empirical_two_sided_p']:.4f}",
                f"sd={values['null_sd']:.4f}",
            )
