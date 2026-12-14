#!/usr/bin/env python3
"""Analyze Project Score CRISPR dependencies in breast cancer models."""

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
DATA = ROOT / "data" / "sanger"
RESULTS = ROOT / "analysis" / "results"
FIGURES = ROOT / "analysis" / "figures"
GENES = [
    "ERBB2", "GRB7", "STARD3", "MIEN1", "NR1D1", "PGAP3", "MED1",
    "TNFRSF13B", "KCNJ12", "RFC2", "EGFR", "ERBB3", "ERBB4", "MAPK1",
    "MAPK3", "AKT1", "MTOR", "PIK3CA", "PTEN", "ESR1", "PGR", "GAPDH",
    "ACTB", "RPL5", "POLR2A", "PSMA1", "A1BG",
]
AMPLICON_GENES = [
    "ERBB2", "GRB7", "STARD3", "MIEN1", "NR1D1", "PGAP3", "MED1",
    "TNFRSF13B", "KCNJ12", "RFC2",
]


def read_score_matrix() -> tuple[pd.DataFrame, pd.DataFrame]:
    path = DATA / "Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_20250624.zip"
    with zipfile.ZipFile(path) as archive:
        name = next(item for item in archive.namelist() if "scaled_bayesian" in item)
        with archive.open(name) as handle:
            metadata = [handle.readline().decode().rstrip().split("\t") for _ in range(4)]
        with archive.open(name) as handle:
            scores = pd.read_csv(handle, sep="\t", header=0, skiprows=[1, 2, 3, 4])
    model_ids = metadata[1][3:]
    sources = metadata[2][3:]
    qc = metadata[3][3:]
    model_names = scores.columns[3:]
    score_values = scores.iloc[:, 3:].astype(float)
    score_values.index = scores.iloc[:, 1]
    score_values = score_values.loc[~score_values.index.duplicated()].T
    score_values.index = pd.MultiIndex.from_arrays(
        [model_ids, sources, qc, model_names],
        names=["model_id", "source", "qc_pass", "model_name"],
    )
    screen_metadata = pd.DataFrame({
        "model_id": model_ids,
        "source": sources,
        "qc_pass": qc,
        "model_name": model_names,
        "screen_column": [f"screen_{index}" for index in range(len(model_ids))],
    })
    return score_values, screen_metadata


def read_expression(model_ids: list[str]) -> pd.DataFrame:
    path = DATA / "rnaseq_merged_20260323.zip"
    with zipfile.ZipFile(path) as archive:
        name = "rnaseq_merged_rsem_tpm_20260323.csv"
        with archive.open(name) as handle:
            header = pd.read_csv(handle, nrows=0).columns.tolist()
        available = [column for column in header if column in set(model_ids)]
        usecols = [0, 1, 2] + [header.index(column) for column in available]
        with archive.open(name) as handle:
            expression = pd.read_csv(handle, header=0, skiprows=[1, 2, 3], usecols=usecols)
    gene_ids = pd.read_csv(DATA / "gene_identifiers_20241212.csv")
    symbol_map = gene_ids.set_index("gene_id").hgnc_symbol.to_dict()
    expression = expression.set_index(expression.columns[2])
    expression.index = expression.index.map(symbol_map)
    expression = expression.loc[~expression.index.isna()]
    expression = expression.drop(columns=[expression.columns[0], expression.columns[1]])
    expression = expression.apply(pd.to_numeric, errors="coerce")
    expression = expression.groupby(level=0).median(numeric_only=True)
    expression.columns = available
    expression = expression.T
    return expression[[gene for gene in GENES if gene in expression.columns]]


def read_depmap_copy_number() -> pd.DataFrame:
    path = ROOT / "data" / "depmap" / "OmicsAbsoluteCNGene.csv"
    header = pd.read_csv(path, nrows=0).columns.tolist()
    column_map = {
        "ERBB2": "ERBB2 (2064)", "GRB7": "GRB7 (2886)", "STARD3": "STARD3 (10948)",
        "MIEN1": "MIEN1 (84299)", "NR1D1": "NR1D1 (9572)", "PGAP3": "PGAP3 (93210)",
        "MED1": "MED1 (5469)", "TNFRSF13B": "TNFRSF13B (8718)", "KCNJ12": "KCNJ12 (3767)",
        "RFC2": "RFC2 (5982)", "EGFR": "EGFR (1956)", "ERBB3": "ERBB3 (2065)",
        "ERBB4": "ERBB4 (2066)", "MAPK1": "MAPK1 (5594)", "MAPK3": "MAPK3 (5595)",
        "AKT1": "AKT1 (207)", "MTOR": "MTOR (2475)", "PIK3CA": "PIK3CA (5290)",
        "PTEN": "PTEN (5728)", "ESR1": "ESR1 (2099)", "PGR": "PGR (5241)",
        "GAPDH": "GAPDH (2597)", "ACTB": "ACTB (60)", "RPL5": "RPL5 (6125)",
        "POLR2A": "POLR2A (5430)", "PSMA1": "PSMA1 (5682)", "A1BG": "A1BG (1)",
    }
    available = {source: gene for gene, source in column_map.items() if source in header}
    table = pd.read_csv(path, usecols=["Unnamed: 0"] + list(available))
    table = table.rename(columns={"Unnamed: 0": "ModelID", **available})
    return table.set_index("ModelID")


def read_protein() -> pd.DataFrame:
    path = DATA / "Proteomics_20250211.zip"
    with zipfile.ZipFile(path) as archive:
        name = "Protein_matrix_averaged_20250211.tsv"
        with archive.open(name) as handle:
            header = pd.read_csv(handle, sep="\t", nrows=0).columns.tolist()
        protein_column = header.index("P04626")
        with archive.open(name) as handle:
            protein = pd.read_csv(
                handle, sep="\t", header=None, skiprows=3,
                usecols=[0, 1, protein_column],
            )
    protein.columns = ["model_name", "model_id", "ERBB2_protein_intensity"]
    protein["ERBB2_protein_intensity"] = pd.to_numeric(
        protein.ERBB2_protein_intensity, errors="coerce"
    )
    return protein.set_index("model_id")[["ERBB2_protein_intensity"]]


def compare_score(values: pd.Series, amplified: pd.Series) -> dict[str, float | int]:
    frame = pd.DataFrame({"value": values, "amplified": amplified}).dropna()
    first = frame.loc[frame.amplified, "value"].to_numpy()
    second = frame.loc[~frame.amplified, "value"].to_numpy()
    if len(first) < 2 or len(second) < 2:
        return {
            "n_amplified": len(first), "n_reference": len(second),
            "median_score_amplified": float(np.median(first)) if len(first) else None,
            "median_score_reference": float(np.median(second)) if len(second) else None,
            "median_difference": None, "cliffs_delta": None, "p_value": None,
        }
    test = stats.mannwhitneyu(first, second, alternative="two-sided", method="asymptotic")
    return {
        "n_amplified": len(first),
        "n_reference": len(second),
        "median_score_amplified": float(np.median(first)),
        "median_score_reference": float(np.median(second)),
        "median_difference": float(np.median(first) - np.median(second)),
        "cliffs_delta": float(2 * test.statistic / (len(first) * len(second)) - 1),
        "p_value": float(test.pvalue),
    }


def main() -> None:
    scores, screen_metadata = read_score_matrix()
    models = pd.read_csv(DATA / "model_list_20261013.csv", low_memory=False)
    breast = models[models.tissue.eq("Breast") & models.model_type.eq("Cell Line")].copy()
    breast_ids = breast.model_id.tolist()
    selected_scores = scores.loc[scores.index.get_level_values("model_id").isin(breast_ids)]
    selected_scores = selected_scores.loc[selected_scores.index.get_level_values("qc_pass") == "TRUE"]
    selected_scores = selected_scores.groupby(level=["model_id", "source"]).mean(numeric_only=True)
    score_rows: list[dict[str, object]] = []
    for (model_id, source), row in selected_scores.iterrows():
        record: dict[str, object] = {"model_id": model_id, "source": source}
        for gene in GENES:
            if gene in scores.columns:
                record[f"{gene}_sbf"] = row[gene]
        score_rows.append(record)
    score_table = pd.DataFrame(score_rows)

    screen_medians = pd.DataFrame({
        "model_id": scores.index.get_level_values("model_id"),
        "source": scores.index.get_level_values("source"),
        "median_gene_score": np.nanmedian(scores.to_numpy(), axis=1),
    }).groupby(["model_id", "source"], as_index=False).median_gene_score.mean()
    score_table = score_table.merge(screen_medians, on=["model_id", "source"], how="left")
    score_table = score_table.merge(
        breast[["model_id", "model_name", "cancer_type_detail", "tissue_status", "COSMIC_ID", "BROAD_ID"]],
        on="model_id", how="left",
    )
    expression = read_expression(score_table.model_id.tolist())
    expression.index.name = "model_id"
    expression = expression.reset_index()
    for gene in GENES:
        if gene in expression:
            expression = expression.rename(columns={gene: f"{gene}_log2tpm"})
    score_table = score_table.merge(expression, on="model_id", how="left")

    depmap_models = pd.read_csv(ROOT / "data" / "depmap" / "Model.csv", low_memory=False)
    depmap_models = depmap_models[["ModelID", "SangerModelID"]].dropna(subset=["SangerModelID"])
    sanger_to_depmap = depmap_models.set_index("SangerModelID").ModelID.to_dict()
    score_table["depmap_model_id"] = score_table.apply(
        lambda row: sanger_to_depmap.get(row.model_id) if row.source == "Sanger" else row.BROAD_ID,
        axis=1,
    )
    copy_number = read_depmap_copy_number().add_suffix("_cn").reset_index()
    score_table = score_table.merge(copy_number, left_on="depmap_model_id", right_on="ModelID", how="left")
    cn_columns = [f"{gene}_cn" for gene in GENES if f"{gene}_cn" in score_table]
    score_table["median_selected_cn"] = score_table[cn_columns].median(axis=1)

    protein = read_protein().reset_index()
    score_table = score_table.merge(protein, on="model_id", how="left")
    score_table["erbb2_amplified"] = score_table.ERBB2_cn.ge(4)
    score_table["erbb2_overexpressed"] = score_table.ERBB2_log2tpm.ge(
        score_table.ERBB2_log2tpm.quantile(0.75)
    )
    score_table["erbb2_residual_sbf"] = score_table.ERBB2_sbf - score_table.median_gene_score
    score_table.to_csv(RESULTS / "project_score_breast_models.csv", index=False)

    cn_subset = score_table[score_table.ERBB2_cn.notna()].copy()
    comparison_rows: list[dict[str, object]] = []
    for gene in GENES:
        score_column = f"{gene}_sbf"
        cn_column = f"{gene}_cn"
        if score_column not in cn_subset or cn_column not in cn_subset:
            continue
        valid = cn_subset[[score_column, cn_column]].dropna()
        amplified = valid[cn_column].ge(4)
        correlation = stats.spearmanr(valid[cn_column], valid[score_column])
        comparison_rows.append({
            "gene": gene,
            "n": len(valid),
            "n_amplified": int(amplified.sum()),
            "spearman_score_vs_cn": float(correlation.statistic),
            "spearman_p": float(correlation.pvalue),
            **compare_score(valid[score_column], amplified),
        })
    gene_comparisons = pd.DataFrame(comparison_rows).sort_values("gene")
    gene_comparisons.to_csv(RESULTS / "project_score_gene_comparisons.csv", index=False)

    sanger_cn_subset = cn_subset[cn_subset.source.eq("Sanger")].copy()
    sanger_comparison_rows: list[dict[str, object]] = []
    for gene in GENES:
        score_column = f"{gene}_sbf"
        cn_column = f"{gene}_cn"
        if score_column not in sanger_cn_subset or cn_column not in sanger_cn_subset:
            continue
        valid = sanger_cn_subset[[score_column, cn_column]].dropna()
        amplified = valid[cn_column].ge(4)
        correlation = stats.spearmanr(valid[cn_column], valid[score_column])
        sanger_comparison_rows.append({
            "gene": gene, "n": len(valid), "n_amplified": int(amplified.sum()),
            "spearman_score_vs_cn": float(correlation.statistic),
            "spearman_p": float(correlation.pvalue),
            **compare_score(valid[score_column], amplified),
        })
    sanger_gene_comparisons = pd.DataFrame(sanger_comparison_rows).sort_values("gene")
    sanger_gene_comparisons.to_csv(RESULTS / "project_score_sanger_gene_comparisons.csv", index=False)

    erbb2_comparison = compare_score(cn_subset.ERBB2_sbf, cn_subset.erbb2_amplified)
    expression_subset = score_table[score_table.ERBB2_log2tpm.notna() & score_table.ERBB2_sbf.notna()]
    expression_comparison = compare_score(expression_subset.ERBB2_sbf, expression_subset.erbb2_overexpressed)
    expression_correlation = stats.spearmanr(expression_subset.ERBB2_log2tpm, expression_subset.ERBB2_sbf)
    protein_comparison = compare_score(cn_subset.ERBB2_sbf, cn_subset.erbb2_amplified)

    adjusted = sanger_cn_subset[[
        "ERBB2_sbf", "erbb2_amplified", "GRB7_cn", "median_selected_cn", "model_id"
    ]].dropna().copy()
    adjusted["amplified_int"] = adjusted.erbb2_amplified.astype(int)
    model = smf.ols(
        "ERBB2_sbf ~ amplified_int + GRB7_cn + median_selected_cn", data=adjusted
    ).fit(cov_type="HC3")
    adjusted_summary = {
        "n": int(model.nobs),
        "amplification_beta": float(model.params["amplified_int"]),
        "amplification_ci_low": float(model.conf_int().loc["amplified_int", 0]),
        "amplification_ci_high": float(model.conf_int().loc["amplified_int", 1]),
        "amplification_p": float(model.pvalues["amplified_int"]),
        "grb7_cn_beta": float(model.params["GRB7_cn"]),
        "grb7_cn_p": float(model.pvalues["GRB7_cn"]),
        "median_selected_cn_beta": float(model.params["median_selected_cn"]),
        "median_selected_cn_p": float(model.pvalues["median_selected_cn"]),
        "r_squared": float(model.rsquared),
    }

    amplicon = gene_comparisons[gene_comparisons.gene.isin(AMPLICON_GENES)].sort_values(
        "spearman_score_vs_cn", ascending=False
    )
    amplicon["rank_by_score_cn_rho"] = np.arange(1, len(amplicon) + 1)
    amplicon.to_csv(RESULTS / "project_score_amplicon_specificity.csv", index=False)

    source_summary = score_table.groupby("source").agg(
        screens=("model_id", "size"),
        models_with_expression=("ERBB2_log2tpm", "count"),
        models_with_cn=("ERBB2_cn", "count"),
        models_amplified=("erbb2_amplified", "sum"),
    ).reset_index()
    source_summary.to_csv(RESULTS / "project_score_source_summary.csv", index=False)

    source_stratified: list[dict[str, object]] = []
    for source in ["Broad", "Sanger"]:
        subset = cn_subset[cn_subset.source.eq(source)].copy()
        correlation = stats.spearmanr(subset.ERBB2_cn, subset.ERBB2_sbf)
        source_stratified.append({
            "source": source,
            "spearman_score_vs_cn": float(correlation.statistic),
            "spearman_p": float(correlation.pvalue),
            **compare_score(subset.ERBB2_sbf, subset.erbb2_amplified),
        })
    source_stratified_table = pd.DataFrame(source_stratified)
    source_stratified_table.to_csv(RESULTS / "project_score_source_stratified.csv", index=False)

    model_level = cn_subset.groupby("model_id").agg(
        ERBB2_cn=("ERBB2_cn", "first"),
        ERBB2_sbf=("ERBB2_sbf", "mean"),
        erbb2_amplified=("erbb2_amplified", "first"),
    ).dropna()
    model_level_comparison = compare_score(model_level.ERBB2_sbf, model_level.erbb2_amplified)
    model_level_correlation = stats.spearmanr(model_level.ERBB2_cn, model_level.ERBB2_sbf)
    model_level_expression = expression_subset.groupby("model_id").agg(
        ERBB2_log2tpm=("ERBB2_log2tpm", "first"),
        ERBB2_sbf=("ERBB2_sbf", "mean"),
    ).dropna()
    model_level_expression_correlation = stats.spearmanr(
        model_level_expression.ERBB2_log2tpm, model_level_expression.ERBB2_sbf
    )

    summary = {
        "score_direction": "higher scaled Bayesian factor indicates stronger proliferation dependency",
        "breast_models_total": len(breast),
        "screened_breast_model_source_rows": len(score_table),
        "screened_unique_models": int(score_table.model_id.nunique()),
        "models_with_expression": int(score_table.ERBB2_log2tpm.notna().sum()),
        "models_with_absolute_cn": int(score_table.ERBB2_cn.notna().sum()),
        "unique_models_with_absolute_cn": int(cn_subset.model_id.nunique()),
        "amplified_models_cn_ge_4": int(cn_subset.erbb2_amplified.sum()),
        "erbb2_amplification_comparison": erbb2_comparison,
        "erbb2_expression_high_quartile_comparison": expression_comparison,
        "erbb2_expression_score_spearman": float(expression_correlation.statistic),
        "erbb2_expression_score_p": float(expression_correlation.pvalue),
        "source_stratified_amplification": source_stratified,
        "model_level_average_sensitivity": {
            "n": len(model_level),
            "spearman_score_vs_cn": float(model_level_correlation.statistic),
            "spearman_p": float(model_level_correlation.pvalue),
            **model_level_comparison,
        },
        "model_level_expression_sensitivity": {
            "n": len(model_level_expression),
            "spearman_expression_score": float(model_level_expression_correlation.statistic),
            "spearman_p": float(model_level_expression_correlation.pvalue),
        },
        "adjusted_amplification_model": adjusted_summary,
        "source_summary": source_summary.to_dict(orient="records"),
        "amplicon_specificity": amplicon[["gene", "rank_by_score_cn_rho", "spearman_score_vs_cn", "spearman_p", "median_difference", "cliffs_delta", "p_value"]].to_dict(orient="records"),
    }
    (RESULTS / "project_score_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    sns.set_theme(style="whitegrid")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    sns.scatterplot(
        data=cn_subset, x="ERBB2_cn", y="ERBB2_sbf", hue="erbb2_amplified",
        s=45, alpha=0.8, ax=axes[0],
    )
    axes[0].set(title="Project Score: ERBB2 copy number and dependency", xlabel="ERBB2 absolute copy number", ylabel="ERBB2 scaled Bayesian factor")
    plot_genes = ["ERBB2", "GRB7", "STARD3", "MED1", "NR1D1", "RPL5", "A1BG"]
    box_rows = []
    for gene in plot_genes:
        if f"{gene}_sbf" not in cn_subset:
            continue
        for amplified in [False, True]:
            values = cn_subset.loc[cn_subset.erbb2_amplified.eq(amplified), f"{gene}_sbf"].dropna()
            box_rows.extend({"gene": gene, "group": "ERBB2 CN>=4" if amplified else "ERBB2 CN<4", "score": value} for value in values)
    box_data = pd.DataFrame(box_rows)
    sns.boxplot(data=box_data, x="gene", y="score", hue="group", ax=axes[1])
    axes[1].set(title="Dependency scores by ERBB2 amplification", xlabel="", ylabel="Scaled Bayesian factor")
    axes[1].tick_params(axis="x", rotation=35)
    fig.tight_layout()
    fig.savefig(FIGURES / "project_score_erbb2_dependency.png", dpi=180)
    plt.close(fig)

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
