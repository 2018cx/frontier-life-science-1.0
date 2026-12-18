#!/usr/bin/env python3
"""Analyze deposited bulk RNA-seq counts for TNIK in IPF lung."""

from __future__ import annotations

import csv
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf


ROOT = Path("/app")
DATA = ROOT / "data" / "disease"
OUT = ROOT / "analysis"


def parse_series_matrix(path: Path) -> pd.DataFrame:
    titles: list[str] | None = None
    characteristic_rows: list[list[str]] = []
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if not line.startswith("!Sample_"):
                continue
            fields = next(csv.reader([line], delimiter="\t"))
            values = [x.strip().strip('"') for x in fields[1:]]
            if line.startswith("!Sample_title\t"):
                titles = values
            elif line.startswith("!Sample_characteristics_ch1\t"):
                characteristic_rows.append(values)
    assert titles is not None and titles
    records: list[dict[str, str]] = [{} for _ in titles]
    for values in characteristic_rows:
        keys = [v.split(":", 1)[0].strip() if ":" in v else "missing_key" for v in values]
        key = max(set(keys), key=keys.count)
        mixed_keys = len(set(keys)) > 1
        for i, value in enumerate(values):
            column = f"{key}__{keys[i]}" if mixed_keys else key
            records[i][column] = value.split(":", 1)[1].strip() if ":" in value else value
    return pd.DataFrame(records, index=titles)


def ols_cluster(formula: str, frame: pd.DataFrame, groups: str):
    model = smf.ols(formula, data=frame).fit(
        cov_type="cluster", cov_kwds={"groups": frame[groups], "use_correction": True}
    )
    return model


def summarize_group(x: np.ndarray) -> dict[str, float]:
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    q = np.quantile(x, [0.25, 0.5, 0.75])
    return {
        "n": int(len(x)),
        "mean": float(np.mean(x)),
        "sd": float(np.std(x, ddof=1)),
        "median": float(q[1]),
        "q1": float(q[0]),
        "q3": float(q[2]),
        "min": float(np.min(x)),
        "max": float(np.max(x)),
    }


def analyze_gse150910() -> dict:
    meta = parse_series_matrix(DATA / "bulk_series_matrix.txt.gz")
    counts = pd.read_csv(
        DATA / "bulk_counts.csv.gz",
        index_col=0,
    )
    common = meta.index.intersection(counts.columns)
    meta = meta.loc[common].copy()
    counts = counts.loc[:, common]
    tnik = counts.loc["TNIK"].astype(float)
    libsize = counts.sum(axis=0).astype(float)
    meta["tnik"] = tnik
    meta["libsize"] = libsize
    meta["log2cpm"] = np.log2(meta.tnik / meta.libsize * 1e6 + 0.5)

    # Keep the deposited IPF/control contrast; chronically inflamed disease is
    # intentionally excluded from the primary comparison.
    meta["diagnosis_clean"] = meta["diagnosis"].str.lower().str.strip()
    d = meta.loc[meta.diagnosis_clean.isin(["ipf", "control"])].copy()
    d["is_ipf"] = (d.diagnosis_clean == "ipf").astype(int)
    d["is_explant"] = (d["sample type"].str.lower() == "explant").astype(int)
    d["is_smoked"] = np.where(
        d["ever_smoked"].str.lower().eq("yes"),
        1,
        np.where(d["ever_smoked"].str.lower().eq("no"), 0, np.nan),
    )
    d["age_num"] = pd.to_numeric(d["age"], errors="coerce")
    d["sex_male"] = np.where(
        d["Sex"].str.lower().eq("male"),
        1,
        np.where(d["Sex"].str.lower().eq("female"), 0, np.nan),
    )

    unadjusted = smf.ols("log2cpm ~ is_ipf", data=d).fit(cov_type="HC3")
    # Samples are cross-sectional here, so heteroskedasticity-robust (HC3)
    # standard errors are appropriate. Platform batch and institution are
    # explicitly retained because they differ strongly between diagnosis arms.
    cov = d.dropna(subset=["is_explant", "is_smoked", "age_num", "sex_male"]).copy()
    adjusted = smf.ols(
        "log2cpm ~ is_ipf + is_explant + is_smoked + age_num + sex_male "
        "+ C(batch) + C(institution)",
        data=cov,
    ).fit(
        cov_type="HC3"
    )
    a = d.loc[d.is_ipf.eq(1), "log2cpm"]
    b = d.loc[d.is_ipf.eq(0), "log2cpm"]
    mw = stats.mannwhitneyu(a, b, alternative="two-sided")
    return {
        "dataset": "GSE150910",
        "n_ipf": int(len(a)),
        "n_control": int(len(b)),
        "tnik_raw_counts": {
            "ipf": summarize_group(d.loc[d.is_ipf.eq(1), "tnik"]),
            "control": summarize_group(d.loc[d.is_ipf.eq(0), "tnik"]),
        },
        "log2cpm": {
            "ipf": summarize_group(a),
            "control": summarize_group(b),
            "difference_ipf_minus_control": float(a.mean() - b.mean()),
        },
        "ols_hc3_unadjusted": {
            "estimate_ipf": float(unadjusted.params["is_ipf"]),
            "se": float(unadjusted.bse["is_ipf"]),
            "ci95": list(map(float, unadjusted.conf_int().loc["is_ipf"])),
            "p": float(unadjusted.pvalues["is_ipf"]),
        },
        "ols_hc3_adjusted": {
            "n": int(adjusted.nobs),
            "estimate_ipf": float(adjusted.params["is_ipf"]),
            "se": float(adjusted.bse["is_ipf"]),
            "ci95": list(map(float, adjusted.conf_int().loc["is_ipf"])),
            "p": float(adjusted.pvalues["is_ipf"]),
            "covariates": ["sample_type", "ever_smoked", "age", "sex", "batch", "institution"],
        },
        "mann_whitney_two_sided_p": float(mw.pvalue),
    }


def analyze_gse213001() -> dict:
    meta = parse_series_matrix(DATA / "GSE213001_series_matrix.txt.gz")
    counts = pd.read_csv(DATA / "GSE213001_raw_counts.csv.gz", index_col=0)
    common = meta.index.intersection(counts.columns)
    meta = meta.loc[common].copy()
    counts = counts.loc[:, common]
    tnik = counts.loc["ENSG00000154310"].astype(float)
    libsize = counts.sum(axis=0).astype(float)
    meta["tnik"] = tnik
    meta["libsize"] = libsize
    meta["log2cpm"] = np.log2(meta.tnik / meta.libsize * 1e6 + 0.5)

    meta["disease"] = np.where(
        meta.group.str.startswith("IPF"),
        "IPF",
        np.where(meta.group.str.startswith("NDC"), "NDC", "other"),
    )
    d = meta.loc[meta.disease.isin(["IPF", "NDC"]) & meta.lunglocation.isin(["Apex", "Base"])].copy()
    d["is_ipf"] = (d.disease == "IPF").astype(int)
    d["is_base"] = (d.lunglocation == "Base").astype(int)
    model = ols_cluster("log2cpm ~ is_ipf + is_base", d, "donorid")
    interaction = ols_cluster("log2cpm ~ is_ipf * is_base", d, "donorid")

    # Matched-region contrast: one value per donor, so donor clustering is moot.
    piv = d.pivot_table(index="donorid", columns="lunglocation", values="log2cpm", aggfunc="mean")
    piv = piv.dropna(subset=["Apex", "Base"])
    disease_by_donor = d.groupby("donorid")["disease"].first()
    piv["disease"] = disease_by_donor.loc[piv.index]
    piv["base_minus_apex"] = piv["Base"] - piv["Apex"]
    ipf_delta = piv.loc[piv.disease.eq("IPF"), "base_minus_apex"]
    ndc_delta = piv.loc[piv.disease.eq("NDC"), "base_minus_apex"]
    delta_mw = stats.mannwhitneyu(ipf_delta, ndc_delta, alternative="two-sided")
    delta_ttest = stats.ttest_ind(ipf_delta, ndc_delta, equal_var=False)

    # Aggregate to donors for physiological severity correlations.
    ipf = meta.loc[meta.disease.eq("IPF") & meta.lunglocation.isin(["Apex", "Base"])].copy()
    agg = ipf.groupby("donorid").agg(
        log2cpm=("log2cpm", "mean"),
        fvc=("fvcprebd perc", lambda x: pd.to_numeric(x, errors="coerce").dropna().iloc[0]
             if pd.to_numeric(x, errors="coerce").notna().any() else np.nan),
        dlco=("dlco perc", lambda x: pd.to_numeric(x, errors="coerce").dropna().iloc[0]
              if pd.to_numeric(x, errors="coerce").notna().any() else np.nan),
        severity=("severity", "first"),
    )
    # Values in the range 0.2--1.2 are visibly mis-scaled fractions and are
    # excluded rather than silently multiplied by 100.
    agg.loc[~agg.fvc.between(10, 120), "fvc"] = np.nan
    agg.loc[~agg.dlco.between(10, 120), "dlco"] = np.nan

    correlations = {}
    for column in ["fvc", "dlco"]:
        z = agg.dropna(subset=[column])
        pearson = stats.pearsonr(z[column], z.log2cpm)
        spearman = stats.spearmanr(z[column], z.log2cpm)
        fit = smf.ols(f"log2cpm ~ {column}", data=z).fit()
        correlations[column] = {
            "n_donors": int(len(z)),
            "pearson_r": float(pearson.statistic),
            "pearson_p": float(pearson.pvalue),
            "spearman_rho": float(spearman.statistic),
            "spearman_p": float(spearman.pvalue),
            "slope_tnik_log2cpm_per_unit": float(fit.params[column]),
            "slope_se": float(fit.bse[column]),
            "slope_p": float(fit.pvalues[column]),
        }

    severity_summary = {
        str(k): {
            "n_donors": int(len(g)),
            "tnik_log2cpm": summarize_group(g.log2cpm),
        }
        for k, g in agg.groupby("severity")
    }
    return {
        "dataset": "GSE213001",
        "n_ipf_samples": int((d.disease == "IPF").sum()),
        "n_ndc_samples": int((d.disease == "NDC").sum()),
        "n_ipf_donors": int(d.loc[d.disease.eq("IPF"), "donorid"].nunique()),
        "n_ndc_donors": int(d.loc[d.disease.eq("NDC"), "donorid"].nunique()),
        "log2cpm_by_disease": {
            "IPF": summarize_group(d.loc[d.is_ipf.eq(1), "log2cpm"]),
            "NDC": summarize_group(d.loc[d.is_ipf.eq(0), "log2cpm"]),
        },
        "donor_clustered_model_adjust_region": {
            "estimate_ipf": float(model.params["is_ipf"]),
            "se": float(model.bse["is_ipf"]),
            "ci95": list(map(float, model.conf_int().loc["is_ipf"])),
            "p": float(model.pvalues["is_ipf"]),
            "region_estimate_base": float(model.params["is_base"]),
        },
        "donor_clustered_interaction": {
            "ipf_by_base_estimate": float(interaction.params["is_ipf:is_base"]),
            "se": float(interaction.bse["is_ipf:is_base"]),
            "ci95": list(map(float, interaction.conf_int().loc["is_ipf:is_base"])),
            "p": float(interaction.pvalues["is_ipf:is_base"]),
        },
        "matched_base_minus_apex": {
            "ipf": summarize_group(ipf_delta),
            "ndc": summarize_group(ndc_delta),
            "welch_p": float(delta_ttest.pvalue),
            "mann_whitney_p": float(delta_mw.pvalue),
        },
        "severity_correlations": correlations,
        "severity_categories": severity_summary,
    }


def main():
    results = [analyze_gse150910(), analyze_gse213001()]
    path = OUT / "disease_bulk_results.json"
    path.write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
