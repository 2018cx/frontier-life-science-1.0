#!/usr/bin/env python3
"""Analyze PRISM dose-response viability for HER2-pathway and control compounds."""

from __future__ import annotations

import json
import pathlib

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats
import statsmodels.formula.api as smf


ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "prism"
RESULTS = ROOT / "analysis" / "results"
FIGURES = ROOT / "analysis" / "figures"
DRUGS = {
    "lapatinib": "BRD-K19687926-001-04-1",
    "gefitinib": "BRD-K64052750-001-22-5",
    "erlotinib": "BRD-K70401845-001-15-7",
}


def compare_auc(values: pd.Series, amplified: pd.Series) -> dict[str, float | int]:
    frame = pd.DataFrame({"value": values, "amplified": amplified}).dropna()
    first = frame.loc[frame.amplified, "value"].to_numpy()
    second = frame.loc[~frame.amplified, "value"].to_numpy()
    test = stats.mannwhitneyu(first, second, alternative="two-sided", method="asymptotic")
    return {
        "n_amplified": len(first), "n_reference": len(second),
        "median_auc_amplified": float(np.median(first)),
        "median_auc_reference": float(np.median(second)),
        "median_difference": float(np.median(first) - np.median(second)),
        "cliffs_delta": float(2 * test.statistic / (len(first) * len(second)) - 1),
        "p_value": float(test.pvalue),
    }


def main() -> None:
    info = pd.read_csv(DATA / "prism-repurposing-20q2-secondary-screen-replicate-collapsed-treatment-info.csv")
    selected = info[info.broad_id.isin(DRUGS.values()) & info.screen_id.eq("MTS010")].copy()
    selected = selected.drop_duplicates("column_name")
    if selected.empty:
        raise RuntimeError("No MTS010 dose-response columns found")
    matrix_path = DATA / "prism-repurposing-20q2-secondary-screen-replicate-collapsed-logfold-change.csv"
    matrix = pd.read_csv(matrix_path, usecols=["Unnamed: 0"] + selected.column_name.tolist())
    matrix = matrix.rename(columns={"Unnamed: 0": "row_name"}).set_index("row_name")
    cells = pd.read_csv(DATA / "prism-repurposing-20q2-secondary-screen-cell-line-info.csv")
    breast_cells = cells[
        cells.primary_tissue.eq("breast") & cells.passed_str_profiling.eq(True) & cells.depmap_id.notna()
    ].drop_duplicates("depmap_id")
    matrix = matrix.loc[matrix.index.isin(breast_cells.row_name)]

    long_rows: list[dict[str, object]] = []
    summary_rows: list[dict[str, object]] = []
    for drug, broad_id in DRUGS.items():
        drug_info = selected[selected.broad_id.eq(broad_id)].sort_values("dose")
        drug_matrix = matrix[drug_info.column_name.tolist()].apply(pd.to_numeric, errors="coerce")
        for row_name, values in drug_matrix.iterrows():
            valid = values.dropna()
            if len(valid) < 6:
                continue
            viability = np.exp2(valid.to_numpy())
            doses = drug_info.set_index("column_name").loc[valid.index, "dose"].to_numpy(dtype=float)
            order = np.argsort(doses)
            doses = doses[order]
            viability = viability[order]
            log_viability = np.log2(np.clip(viability, 1e-6, None))
            auc = float(np.mean(viability))
            ic50 = np.nan
            for index in range(len(doses) - 1):
                if log_viability[index] >= -1 and log_viability[index + 1] <= -1:
                    fraction = (log_viability[index] + 1) / (log_viability[index] - log_viability[index + 1])
                    ic50 = float(10 ** (np.log10(doses[index]) + fraction * (np.log10(doses[index + 1]) - np.log10(doses[index]))))
                    break
            depmap_id = breast_cells.set_index("row_name").loc[row_name, "depmap_id"]
            summary_rows.append({
                "depmap_id": depmap_id, "drug": drug, "broad_id": broad_id,
                "n_doses": len(valid), "auc": auc, "ic50_uM": ic50,
                "minimum_viability": float(np.min(viability)),
            })
            for dose, value in zip(doses, viability):
                long_rows.append({"depmap_id": depmap_id, "drug": drug, "dose_uM": dose, "viability": value})
    summary = pd.DataFrame(summary_rows)
    long = pd.DataFrame(long_rows)
    depmap = pd.read_csv(RESULTS / "depmap_breast_models.csv")[[
        "ModelID", "CellLineName", "ERBB2_cn", "ERBB2_log2tpm", "OncotreeSubtype"
    ]].rename(columns={"ModelID": "depmap_id"})
    summary = summary.merge(depmap, on="depmap_id", how="left")
    summary["ERBB2_amplified"] = summary.ERBB2_cn.ge(4)
    summary.to_csv(RESULTS / "prism_drug_response_summary.csv", index=False)
    long.to_csv(RESULTS / "prism_drug_response_long.csv", index=False)

    comparisons: list[dict[str, object]] = []
    for drug in DRUGS:
        valid = summary[summary.drug.eq(drug)].dropna(subset=["ERBB2_cn", "auc"])
        comparisons.append({"drug": drug, **compare_auc(valid.auc, valid.ERBB2_amplified)})
    comparison_table = pd.DataFrame(comparisons)
    comparison_table.to_csv(RESULTS / "prism_drug_comparisons.csv", index=False)

    lapatinib = summary[summary.drug.eq("lapatinib")].dropna(
        subset=["auc", "ERBB2_cn", "ERBB2_log2tpm", "OncotreeSubtype"]
    ).copy()
    model = smf.ols("auc ~ ERBB2_cn + ERBB2_log2tpm + C(OncotreeSubtype)", data=lapatinib).fit(cov_type="HC3")
    adjusted = {
        "n": int(model.nobs),
        "erbb2_cn_beta": float(model.params["ERBB2_cn"]),
        "erbb2_cn_p": float(model.pvalues["ERBB2_cn"]),
        "erbb2_expression_beta": float(model.params["ERBB2_log2tpm"]),
        "erbb2_expression_p": float(model.pvalues["ERBB2_log2tpm"]),
        "r_squared": float(model.rsquared),
    }
    output = {
        "data": "PRISM Repurposing 20Q2 replicate-collapsed log2 viability, MTS010",
        "trastuzumab_present": bool(info.name.str.contains("trastuzumab", case=False, na=False).any()),
        "breast_models_in_matrix": len(breast_cells),
        "models_with_lapatinib_and_cn": int(len(lapatinib)),
        "comparisons_lower_auc_is_more_sensitive": comparison_table.to_dict(orient="records"),
        "lapatinib_adjusted_model": adjusted,
    }
    (RESULTS / "prism_summary.json").write_text(json.dumps(output, indent=2) + "\n")

    sns.set_theme(style="whitegrid")
    fig, ax = plt.subplots(figsize=(7, 4.5))
    plot_long = long[long.drug.eq("lapatinib")].merge(
        summary[summary.drug.eq("lapatinib")][["depmap_id", "ERBB2_amplified"]],
        on="depmap_id", how="left",
    ).dropna(subset=["ERBB2_amplified"])
    for amplified, label in [(True, "ERBB2 CN>=4"), (False, "ERBB2 CN<4")]:
        group = plot_long[plot_long.ERBB2_amplified.eq(amplified)]
        medians = group.groupby("dose_uM").viability.median()
        ax.plot(medians.index, medians.values, marker="o", label=label)
    ax.set(
        title="PRISM lapatinib dose response in breast models",
        xlabel="Lapatinib concentration (uM, log scale)", ylabel="Median viability",
        xscale="log",
    )
    ax.legend()
    fig.tight_layout()
    fig.savefig(FIGURES / "prism_lapatinib_dose_response.png", dpi=180)
    plt.close(fig)
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
