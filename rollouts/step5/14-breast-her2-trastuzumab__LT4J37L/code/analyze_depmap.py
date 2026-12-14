#!/usr/bin/env python3
"""Replicate ERBB2 dependency analysis in DepMap 24Q4 breast models."""

from __future__ import annotations

import json
import pathlib
import zipfile

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats
import statsmodels.formula.api as smf


ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "depmap"
RESULTS = ROOT / "analysis" / "results"
FIGURES = ROOT / "analysis" / "figures"
COLUMNS = {
    "ERBB2": "ERBB2 (2064)",
    "GRB7": "GRB7 (2886)",
    "STARD3": "STARD3 (10948)",
    "MIEN1": "MIEN1 (84299)",
    "NR1D1": "NR1D1 (9572)",
    "PGAP3": "PGAP3 (93210)",
    "MED1": "MED1 (5469)",
    "EGFR": "EGFR (1956)",
    "ERBB3": "ERBB3 (2065)",
    "MAPK1": "MAPK1 (5594)",
    "AKT1": "AKT1 (207)",
    "RPL5": "RPL5 (6125)",
    "PSMA1": "PSMA1 (5682)",
    "A1BG": "A1BG (1)",
}


def read_selected(path: pathlib.Path, rename: dict[str, str]) -> pd.DataFrame:
    header = pd.read_csv(path, nrows=0).columns.tolist()
    available = {source: target for target, source in rename.items() if source in header}
    table = pd.read_csv(path, usecols=["Unnamed: 0"] + list(available))
    table = table.rename(columns={"Unnamed: 0": "ModelID", **{source: target for source, target in available.items()}})
    return table.set_index("ModelID")


def compare_effect(values: pd.Series, amplified: pd.Series) -> dict[str, float | int]:
    frame = pd.DataFrame({"value": values, "amplified": amplified}).dropna()
    first = frame.loc[frame.amplified, "value"].to_numpy()
    second = frame.loc[~frame.amplified, "value"].to_numpy()
    test = stats.mannwhitneyu(first, second, alternative="two-sided", method="asymptotic")
    return {
        "n_amplified": len(first),
        "n_reference": len(second),
        "median_effect_amplified": float(np.median(first)),
        "median_effect_reference": float(np.median(second)),
        "median_difference": float(np.median(first) - np.median(second)),
        "cliffs_delta": float(2 * test.statistic / (len(first) * len(second)) - 1),
        "p_value": float(test.pvalue),
    }


def sanger_screened_ids() -> set[str]:
    path = ROOT / "data" / "sanger" / "Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_20250624.zip"
    with zipfile.ZipFile(path) as archive:
        name = next(item for item in archive.namelist() if "scaled_bayesian" in item)
        with archive.open(name) as handle:
            handle.readline()
            model_ids = handle.readline().decode().rstrip().split("\t")[3:]
            sources = handle.readline().decode().rstrip().split("\t")[3:]
    return {model_id for model_id, source in zip(model_ids, sources) if source == "Sanger"}


def main() -> None:
    models = pd.read_csv(DATA / "Model.csv", low_memory=False)
    breast = models[
        models.OncotreeLineage.eq("Breast")
        & ~models.OncotreePrimaryDisease.eq("Breast Ductal Carcinoma In Situ")
        & ~models.EngineeredModel.eq(True)
    ].copy()
    copy_number = read_selected(DATA / "OmicsAbsoluteCNGene.csv", COLUMNS)
    expression = read_selected(DATA / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", COLUMNS)
    gene_effect = read_selected(DATA / "CRISPRGeneEffect.csv", COLUMNS)
    table = breast.set_index("ModelID")[
        ["CellLineName", "OncotreePrimaryDisease", "OncotreeSubtype", "SangerModelID"]
    ].join(copy_number.add_suffix("_cn")).join(expression.add_suffix("_log2tpm")).join(
        gene_effect.add_suffix("_effect")
    )
    table["ERBB2_amplified"] = table.ERBB2_cn.ge(4)
    table["ERBB2_overexpressed"] = table.ERBB2_log2tpm.ge(table.ERBB2_log2tpm.quantile(0.75))
    table = table.reset_index()
    table.to_csv(RESULTS / "depmap_breast_models.csv", index=False)

    comparison_rows: list[dict[str, object]] = []
    for gene in COLUMNS:
        effect_column = f"{gene}_effect"
        cn_column = f"{gene}_cn"
        if effect_column not in table or cn_column not in table:
            continue
        valid = table[[effect_column, cn_column]].dropna()
        amplified = valid[cn_column].ge(4)
        correlation = stats.spearmanr(valid[cn_column], valid[effect_column])
        comparison_rows.append({
            "gene": gene,
            "n": len(valid),
            "n_amplified": int(amplified.sum()),
            "spearman_effect_vs_cn": float(correlation.statistic),
            "spearman_p": float(correlation.pvalue),
            **compare_effect(valid[effect_column], amplified),
        })
    gene_comparisons = pd.DataFrame(comparison_rows).sort_values("gene")
    gene_comparisons.to_csv(RESULTS / "depmap_gene_comparisons.csv", index=False)

    valid = table.dropna(subset=["ERBB2_cn", "ERBB2_effect"]).copy()
    erbb2_comparison = compare_effect(valid.ERBB2_effect, valid.ERBB2_amplified)
    expression_valid = table.dropna(subset=["ERBB2_log2tpm", "ERBB2_effect"]).copy()
    expression_comparison = compare_effect(expression_valid.ERBB2_effect, expression_valid.ERBB2_overexpressed)
    expression_correlation = stats.spearmanr(expression_valid.ERBB2_log2tpm, expression_valid.ERBB2_effect)

    adjusted = table.dropna(subset=[
        "ERBB2_effect", "ERBB2_cn", "ERBB2_log2tpm", "OncotreeSubtype"
    ]).copy()
    model = smf.ols(
        "ERBB2_effect ~ ERBB2_cn + ERBB2_log2tpm + C(OncotreeSubtype)", data=adjusted
    ).fit(cov_type="HC3")
    cn_overlap = table.dropna(subset=["ERBB2_cn", "GRB7_cn"])
    cn_correlation = float(cn_overlap.ERBB2_cn.corr(cn_overlap.GRB7_cn))
    adjusted_summary = {
        "n": int(model.nobs),
        "erbb2_cn_beta": float(model.params["ERBB2_cn"]),
        "erbb2_cn_ci_low": float(model.conf_int().loc["ERBB2_cn", 0]),
        "erbb2_cn_ci_high": float(model.conf_int().loc["ERBB2_cn", 1]),
        "erbb2_cn_p": float(model.pvalues["ERBB2_cn"]),
        "erbb2_expression_beta": float(model.params["ERBB2_log2tpm"]),
        "erbb2_expression_p": float(model.pvalues["ERBB2_log2tpm"]),
        "r_squared": float(model.rsquared),
        "erbb2_grb7_cn_pearson_r": cn_correlation,
        "erbb2_grb7_cn_identical_fraction": float((cn_overlap.ERBB2_cn == cn_overlap.GRB7_cn).mean()),
        "grb7_adjustment": "omitted because ERBB2 and GRB7 absolute copy numbers are collinear",
    }

    sanger_ids = sanger_screened_ids()
    independent = table[~table.SangerModelID.isin(sanger_ids)].copy()
    independent_valid = independent.dropna(subset=["ERBB2_cn", "ERBB2_effect"])
    independent_comparison = compare_effect(independent_valid.ERBB2_effect, independent_valid.ERBB2_amplified)
    overlap_count = int(table.SangerModelID.isin(sanger_ids).sum())

    summary = {
        "release": "DepMap 24Q4 Public",
        "score_direction": "more negative Chronos gene effect indicates stronger proliferation dependency",
        "breast_models_nonengineered_invasive_or_other": len(breast),
        "models_with_effect_and_cn": len(valid),
        "models_amplified_cn_ge_4": int(valid.ERBB2_amplified.sum()),
        "models_overexpressed_top_quartile": int(expression_valid.ERBB2_overexpressed.sum()),
        "erbb2_amplification_comparison": erbb2_comparison,
        "erbb2_expression_comparison": expression_comparison,
        "erbb2_expression_effect_spearman": float(expression_correlation.statistic),
        "erbb2_expression_effect_p": float(expression_correlation.pvalue),
        "adjusted_model": adjusted_summary,
        "sanger_project_score_overlap_models": overlap_count,
        "independent_models": len(independent_valid),
        "independent_amplified_models": int(independent_valid.ERBB2_amplified.sum()),
        "independent_amplification_comparison": independent_comparison,
    }
    (RESULTS / "depmap_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    sns.set_theme(style="whitegrid")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    sns.scatterplot(
        data=valid, x="ERBB2_cn", y="ERBB2_effect", hue="ERBB2_amplified",
        s=45, alpha=0.8, ax=axes[0],
    )
    axes[0].set(title="DepMap 24Q4: ERBB2 copy number and dependency", xlabel="ERBB2 absolute copy number", ylabel="ERBB2 Chronos gene effect")
    plot_genes = ["ERBB2", "GRB7", "STARD3", "MED1", "NR1D1", "RPL5", "A1BG"]
    box_rows = []
    for gene in plot_genes:
        effect_column = f"{gene}_effect"
        if effect_column not in valid:
            continue
        for amplified in [False, True]:
            values = valid.loc[valid.ERBB2_amplified.eq(amplified), effect_column].dropna()
            box_rows.extend({"gene": gene, "group": "ERBB2 CN>=4" if amplified else "ERBB2 CN<4", "effect": value} for value in values)
    sns.boxplot(data=pd.DataFrame(box_rows), x="gene", y="effect", hue="group", ax=axes[1])
    axes[1].set(title="Dependency scores by ERBB2 amplification", xlabel="", ylabel="Chronos gene effect")
    axes[1].tick_params(axis="x", rotation=35)
    fig.tight_layout()
    fig.savefig(FIGURES / "depmap_erbb2_dependency.png", dpi=180)
    plt.close(fig)

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
