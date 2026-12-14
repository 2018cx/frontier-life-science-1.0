#!/usr/bin/env python3
"""Test the ERBB2 amplification/overexpression association in TCGA-BRCA."""

from __future__ import annotations

import json
import pathlib

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests


ROOT = pathlib.Path(__file__).resolve().parents[1]
RESULTS = ROOT / "analysis" / "results"
FIGURES = ROOT / "analysis" / "figures"
RNG = np.random.default_rng(20261210)


def cliffs_delta(first: np.ndarray, second: np.ndarray) -> float:
    test = stats.mannwhitneyu(first, second, alternative="two-sided", method="asymptotic")
    return float(2 * test.statistic / (len(first) * len(second)) - 1)


def median_effect(first: np.ndarray, second: np.ndarray, bootstrap: int = 5000) -> dict[str, float]:
    difference = float(np.median(first) - np.median(second))
    values = np.empty(bootstrap)
    for index in range(bootstrap):
        values[index] = np.median(RNG.choice(first, len(first), replace=True)) - np.median(
            RNG.choice(second, len(second), replace=True)
        )
    return {
        "median_difference": difference,
        "median_difference_ci_low": float(np.quantile(values, 0.025)),
        "median_difference_ci_high": float(np.quantile(values, 0.975)),
    }


def group_comparison(values: pd.Series, amplified: pd.Series) -> dict[str, float | int]:
    frame = pd.DataFrame({"value": values, "amplified": amplified}).dropna()
    first = frame.loc[frame.amplified, "value"].to_numpy()
    second = frame.loc[~frame.amplified, "value"].to_numpy()
    if len(first) < 3 or len(second) < 3:
        return {"n_amplified": len(first), "n_reference": len(second)}
    test = stats.mannwhitneyu(first, second, alternative="two-sided", method="asymptotic")
    result: dict[str, float | int] = {
        "n_amplified": len(first),
        "n_reference": len(second),
        "median_amplified": float(np.median(first)),
        "median_reference": float(np.median(second)),
        "fold_change": float(2 ** (np.median(first) - np.median(second))),
        "cliffs_delta": cliffs_delta(first, second),
        "mann_whitney_u": float(test.statistic),
        "p_value": float(test.pvalue),
    }
    result.update(median_effect(first, second))
    return result


def main() -> None:
    long = pd.read_csv(RESULTS / "tcga_molecular_long.csv")
    samples = pd.read_csv(RESULTS / "tcga_sample_metadata.csv")
    primary = set(samples.loc[samples.sampleType.eq("Primary Solid Tumor"), "sampleId"])
    long = long[long.sampleId.isin(primary)].copy()
    wide = long.pivot(index="sampleId", columns=["profile", "gene"], values="value").sort_index()
    expression = np.log2(wide["expression"] + 1)
    gistic = wide["gistic"]
    log2cna = wide["log2cna"]
    erbb2_amp = gistic.ERBB2.eq(2)
    erbb2_diploid = gistic.ERBB2.eq(0)

    qc = {
        "primary_samples": len(primary),
        "samples_with_expression": int(wide["expression"].ERBB2.notna().sum()),
        "samples_with_gistic": int(gistic.ERBB2.notna().sum()),
        "samples_with_log2cna": int(log2cna.ERBB2.notna().sum()),
        "erbb2_gistic_counts": {str(k): int(v) for k, v in gistic.ERBB2.value_counts().sort_index().items()},
        "high_amplification_prevalence": float(erbb2_amp.sum() / gistic.ERBB2.notna().sum()),
        "expression_gt_log2cna_correlation_spearman": float(
            stats.spearmanr(log2cna.ERBB2, expression.ERBB2, nan_policy="omit").statistic
        ),
        "expression_gt_log2cna_correlation_p": float(
            stats.spearmanr(log2cna.ERBB2, expression.ERBB2, nan_policy="omit").pvalue
        ),
    }
    (RESULTS / "tcga_qc.json").write_text(json.dumps(qc, indent=2) + "\n")

    control_genes = [
        "ERBB2", "GRB7", "STARD3", "MIEN1", "NR1D1", "PGAP3", "MED1",
        "ERBB3", "EGFR", "ERBB4", "MAPK1", "MAPK3", "AKT1", "MTOR",
        "PIK3CA", "ESR1", "PGR", "GAPDH", "ACTB", "RPL5", "POLR2A", "PSMA1",
    ]
    rows: list[dict[str, object]] = []
    for gene in control_genes:
        if gene not in expression:
            continue
        amplified = gistic[gene].eq(2)
        reference = gistic[gene].eq(0)
        comparison = group_comparison(expression[gene], amplified)
        valid = log2cna[gene].notna() & expression[gene].notna()
        correlation = stats.spearmanr(log2cna.loc[valid, gene], expression.loc[valid, gene])
        design = pd.DataFrame({
            "expression": expression[gene],
            "log2cna": log2cna[gene],
        }).dropna()
        model = smf.ols("expression ~ log2cna", data=design).fit()
        rows.append({
            "gene": gene,
            "n_high_amplification": int(amplified.sum()),
            "high_amplification_fraction": float(amplified.sum() / gistic[gene].notna().sum()),
            "n_diploid": int(reference.sum()),
            **comparison,
            "spearman_rho_expression_vs_cn": float(correlation.statistic),
            "spearman_p": float(correlation.pvalue),
            "ols_slope_log2_expression_per_log2_cn": float(model.params["log2cna"]),
            "ols_r_squared": float(model.rsquared),
        })
    control_table = pd.DataFrame(rows).sort_values("gene")
    control_table.to_csv(RESULTS / "tcga_gene_control_comparisons.csv", index=False)

    diploid_threshold = float(expression.loc[erbb2_diploid, "ERBB2"].quantile(0.95))
    top_decile_threshold = float(expression.ERBB2.quantile(0.90))
    top_decile = expression.ERBB2.ge(top_decile_threshold)
    erbb2_summary = {
        "diploid_expression_p95_log2_rsem_plus1": diploid_threshold,
        "amplified_above_diploid_p95_fraction": float(
            expression.loc[erbb2_amp, "ERBB2"].ge(diploid_threshold).mean()
        ),
        "top_decile_expression_threshold_log2_rsem_plus1": top_decile_threshold,
        "top_decile_erbb2_high_amplification_fraction": float(erbb2_amp[top_decile].mean()),
        "top_decile_erbb2_high_amplification_enrichment": float(
            erbb2_amp[top_decile].mean() / erbb2_amp.mean()
        ),
        "high_amplification_sensitivity_log2cna_ge_1": group_comparison(
            expression.ERBB2, log2cna.ERBB2.ge(1)
        ),
    }
    (RESULTS / "tcga_erbb2_summary.json").write_text(json.dumps(erbb2_summary, indent=2) + "\n")

    clinical = pd.read_csv(RESULTS / "tcga_subtype_clinical.csv")
    clinical = clinical[clinical.clinicalAttributeId.isin([
        "FRACTION_GENOME_ALTERED", "ONCOTREE_CODE", "CANCER_TYPE_DETAILED"
    ])]
    clinical_wide = clinical.pivot(index="sampleId", columns="clinicalAttributeId", values="value")
    adjusted = pd.DataFrame({
        "expression": expression.ERBB2,
        "erbb2_log2cna": log2cna.ERBB2,
        "grb7_log2cna": log2cna.GRB7,
        "fga": pd.to_numeric(clinical_wide.FRACTION_GENOME_ALTERED, errors="coerce"),
        "histology": clinical_wide.CANCER_TYPE_DETAILED,
    }).dropna()
    adjusted["histology"] = adjusted["histology"].where(
        adjusted["histology"].isin(["Breast Invasive Ductal Carcinoma", "Breast Invasive Lobular Carcinoma"]),
        "Other",
    )
    adjusted_model = smf.ols(
        "expression ~ erbb2_log2cna + grb7_log2cna + fga + C(histology)", data=adjusted
    ).fit()
    adjusted_summary = {
        "n": int(adjusted_model.nobs),
        "erbb2_log2cna_beta": float(adjusted_model.params["erbb2_log2cna"]),
        "erbb2_log2cna_ci_low": float(adjusted_model.conf_int().loc["erbb2_log2cna", 0]),
        "erbb2_log2cna_ci_high": float(adjusted_model.conf_int().loc["erbb2_log2cna", 1]),
        "erbb2_log2cna_p": float(adjusted_model.pvalues["erbb2_log2cna"]),
        "grb7_log2cna_beta": float(adjusted_model.params["grb7_log2cna"]),
        "grb7_log2cna_p": float(adjusted_model.pvalues["grb7_log2cna"]),
        "r_squared": float(adjusted_model.rsquared),
    }
    (RESULTS / "tcga_adjusted_model.json").write_text(json.dumps(adjusted_summary, indent=2) + "\n")

    protein_rows: list[dict[str, object]] = []
    for profile in ["protein", "rppa"]:
        comparison = group_comparison(wide[profile].ERBB2, erbb2_amp)
        protein_rows.append({"profile": profile, **comparison})
    protein_table = pd.DataFrame(protein_rows)
    protein_table.to_csv(RESULTS / "tcga_protein_comparisons.csv", index=False)

    phospho = pd.read_csv(RESULTS / "tcga_phospho_long.csv")
    phospho_rows: list[dict[str, object]] = []
    for stable_id, frame in phospho.groupby("stable_id"):
        values = frame.set_index("sampleId").value
        comparison = group_comparison(values, erbb2_amp)
        phospho_rows.append({
            "stable_id": stable_id,
            "gene": frame.gene.iloc[0],
            "site": frame.site.iloc[0],
            **comparison,
        })
    phospho_table = pd.DataFrame(phospho_rows)
    valid_p = phospho_table.p_value.notna()
    phospho_table.loc[valid_p, "bh_fdr"] = multipletests(
        phospho_table.loc[valid_p, "p_value"], method="fdr_bh"
    )[1]
    phospho_table.to_csv(RESULTS / "tcga_phospho_comparisons.csv", index=False)

    plot_data = pd.DataFrame({
        "log2_CN": log2cna.ERBB2,
        "log2_RSEM_plus1": expression.ERBB2,
        "high_amplification": erbb2_amp,
    }).dropna()
    sns.set_theme(style="whitegrid")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    sns.scatterplot(
        data=plot_data, x="log2_CN", y="log2_RSEM_plus1", hue="high_amplification",
        alpha=0.65, s=18, ax=axes[0],
    )
    axes[0].set(title="TCGA-BRCA: ERBB2 copy number and RNA", xlabel="ERBB2 log2 copy-number value", ylabel="log2(RSEM + 1)")
    box_data = pd.DataFrame({
        "expression": expression.ERBB2,
        "group": np.where(erbb2_amp, "High amplification", np.where(erbb2_diploid, "Diploid", "Other")),
    }).dropna()
    box_data = box_data[box_data.group.isin(["High amplification", "Diploid"])]
    sns.boxplot(data=box_data, x="group", y="expression", ax=axes[1], color="#8da0cb")
    sns.stripplot(data=box_data, x="group", y="expression", ax=axes[1], color="#333333", alpha=0.25, size=2)
    axes[1].set(title="ERBB2 RNA by GISTIC status", xlabel="", ylabel="log2(RSEM + 1)")
    fig.tight_layout()
    fig.savefig(FIGURES / "tcga_erbb2_cn_expression.png", dpi=180)
    plt.close(fig)

    key_phospho = phospho_table[phospho_table.stable_id.isin([
        "ERBB2_pS1024", "ERBB2_pT671", "MAPK1_pT185_Y187", "MAPK3_pT202_Y204"
    ])].copy()
    fig, ax = plt.subplots(figsize=(8, 4.5))
    sns.barplot(data=key_phospho, x="stable_id", y="fold_change", ax=ax, color="#66c2a5")
    ax.axhline(1, color="black", linestyle="--", linewidth=1)
    ax.set(title="CPTAC phosphoprotein fold change: amplified vs diploid", ylabel="Fold change (2^median log2-ratio difference)", xlabel="")
    ax.tick_params(axis="x", rotation=35)
    fig.tight_layout()
    fig.savefig(FIGURES / "tcga_erbb2_phospho.png", dpi=180)
    plt.close(fig)

    print(json.dumps({
        "qc": qc,
        "erbb2": erbb2_summary,
        "adjusted_model": adjusted_summary,
        "protein": protein_table.to_dict(orient="records"),
        "key_phospho": key_phospho.to_dict(orient="records"),
    }, indent=2))


if __name__ == "__main__":
    main()
