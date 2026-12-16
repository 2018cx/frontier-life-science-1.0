#!/usr/bin/env python3
"""Negative-binomial sensitivity analysis for the PARP1 count contrasts.

Integer matrices are analyzed as supplied. RSEM/expected-count matrices are
rounded to the nearest integer and explicitly labelled as a sensitivity only.
Repeated PBMC donors in GSE152418 are represented by their earliest acute draw.
"""

from __future__ import annotations

import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

from analyze_covid_parp import (
    ENSEMBL,
    OUT,
    load_gse147507,
    load_gse152418,
    load_gse157103,
    load_gse171110,
    load_gse179627,
    parse_characteristics,
)

warnings.filterwarnings("ignore")


def run_one(counts, metadata, formula, contrast, parp_row, rounded, cohort, label):
    keep_genes = counts.sum(axis=0) >= 10
    matrix = counts.loc[:, keep_genes].T.copy()
    matrix = np.rint(matrix).astype(int)
    dds = DeseqDataSet(
        counts=matrix,
        metadata=metadata,
        design=formula,
        fit_type="parametric",
        size_factors_fit_type="poscounts",
        refit_cooks=False,
        n_cpus=4,
        quiet=True,
    )
    dds.deseq2()
    stats = DeseqStats(dds, contrast=contrast, cooks_filter=False, independent_filter=True, n_cpus=4, quiet=True)
    stats.summary()
    result = stats.results_df.loc[parp_row]
    return {
        "cohort": cohort,
        "contrast": label,
        "gene": "PARP1",
        "row_id": parp_row,
        "rounded_expected_counts": rounded,
        "formula": formula,
        "baseMean": float(result["baseMean"]),
        "log2FoldChange": float(result["log2FoldChange"]),
        "lfcSE": float(result["lfcSE"]),
        "stat": float(result["stat"]),
        "pvalue": float(result["pvalue"]),
        "padj": float(result["padj"]),
        "n": int(matrix.shape[0]),
        "genes_tested": int(matrix.shape[1]),
    }


def main():
    rows = []

    counts, meta = load_gse157103()
    meta["age_num"] = pd.to_numeric(meta["age (years)"], errors="coerce")
    meta["sex_cat"] = meta["Sex"].fillna("unknown")
    selected = meta[meta["age_num"].notna() & meta["sex_cat"].isin(["male", "female"])].copy()
    selected["group"] = np.where(selected["disease state"] == "COVID-19", "case", "control")
    md = selected[["group", "age_num", "sex_cat"]].copy()
    rows.append(run_one(counts.loc[:, md.index], md, "~group+age_num+sex_cat",
                        ["group", "case", "control"], "PARP1", True,
                        "GSE157103", "COVID-19_vs_non-COVID"))
    covid = selected[selected["disease state"] == "COVID-19"].copy()
    covid["group"] = np.where(covid["icu"] == "yes", "case", "control")
    md = covid[["group", "age_num", "sex_cat"]].copy()
    rows.append(run_one(counts.loc[:, md.index], md, "~group+age_num+sex_cat",
                        ["group", "case", "control"], "PARP1", True,
                        "GSE157103", "ICU_vs_non-ICU_within_COVID"))

    counts, meta = load_gse171110()
    meta["group"] = np.where(meta["status"] == "Severe Covid-19", "case", "control")
    md = meta[["group"]].copy()
    rows.append(run_one(counts.loc[:, md.index], md, "~group", ["group", "case", "control"],
                        "PARP1", True, "GSE171110", "severe_COVID-19_vs_healthy"))

    counts, meta = load_gse152418()
    selected = meta[meta["disease state"].isin(["COVID-19", "Healthy"])].copy()
    selected["days"] = pd.to_numeric(selected["days_post_symptom_onset"], errors="coerce")
    selected["donor"] = selected["!Sample_title"].str.extract(r"(?i)nCoV0*(\d+)", expand=False).fillna(selected["!Sample_title"])
    acute = selected[selected["disease state"] == "COVID-19"].sort_values("days").groupby("donor", sort=False).head(1)
    healthy = selected[selected["disease state"] == "Healthy"]
    selected = pd.concat([acute, healthy])
    selected["group"] = np.where(selected["disease state"] == "COVID-19", "case", "control")
    selected["sex_cat"] = selected["gender"]
    md = selected[["group", "sex_cat"]].copy()
    rows.append(run_one(counts.loc[:, md.index], md, "~group+sex_cat", ["group", "case", "control"],
                        ENSEMBL["PARP1"]["id"], False, "GSE152418", "acute_COVID-19_vs_healthy_PBMC_one_draw_per_donor"))

    counts, meta = load_gse179627()
    selected = meta[meta["immune response"].isin(["symptomatic", "uninfected"])].copy()
    selected["age_num"] = pd.to_numeric(selected["age"], errors="coerce")
    selected = selected[selected["age_num"].notna()].copy()
    selected["group"] = np.where(selected["immune response"] == "symptomatic", "case", "control")
    selected["sex_cat"] = selected["Sex"]
    md = selected[["group", "age_num", "sex_cat"]].copy()
    rows.append(run_one(counts.loc[:, md.index], md, "~group+age_num+sex_cat",
                        ["group", "case", "control"], "PARP1", True,
                        "GSE179627", "symptomatic_COVID-19_vs_uninfected_PBMC"))

    counts, meta = load_gse147507()
    contrasts = {
        "NHBE_SARS-CoV-2_vs_mock": (r"^Series1_NHBE_(Mock|SARS-CoV-2)_[123]$", "SARS-CoV-2"),
        "A549-ACE2_SARS-CoV-2_vs_mock_series6": (r"^Series6_A549-ACE2_(Mock|SARS-CoV-2)_[123]$", "SARS-CoV-2"),
        "Calu3_SARS-CoV-2_vs_mock": (r"^Series7_Calu3_(Mock|SARS-CoV-2)_[123]$", "SARS-CoV-2"),
        "A549-ACE2_SARS-CoV-2_vs_mock_series16": (r"^Series16_A549-ACE2_(Mock|SARS-CoV-2)_[123]$", "SARS-CoV-2"),
    }
    for label, (pattern, positive) in contrasts.items():
        selected = meta[meta.index.str.contains(pattern, regex=True)].copy()
        selected["group"] = np.where(selected.index.str.contains(positive, regex=False), "case", "control")
        md = selected[["group"]].copy()
        rows.append(run_one(counts.loc[:, md.index], md, "~group", ["group", "case", "control"],
                            "PARP1", False, "GSE147507", label))

    result = pd.DataFrame(rows)
    result.to_csv(OUT / "deseq2_parp1_sensitivity.csv", index=False)
    print(result.to_string(index=False))


if __name__ == "__main__":
    main()
