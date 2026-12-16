#!/usr/bin/env python3
"""Independent re-analysis of public COVID-19 RNA-seq counts.

The script uses only GEO count matrices and GEO sample metadata. It asks
whether PARP1 abundance and manually declared PARP1/ADP-ribosylation,
innate-immune, inflammatory, and cell-death modules differ by infection or
severity. These are association tests; RNA abundance is not PARylation.
"""

from __future__ import annotations

import json
import gzip
import math
import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

warnings.filterwarnings("ignore", category=FutureWarning)

ROOT = Path("/app/analysis/geo")
RAW = ROOT / "raw"
META = ROOT / "metadata"
OUT = ROOT / "results"
OUT.mkdir(parents=True, exist_ok=True)

GENE_SETS = json.loads((ROOT / "gene_sets.json").read_text())
ALIASES = json.loads((ROOT / "gene_aliases.json").read_text())
ENSEMBL = json.loads((ROOT / "ensembl_symbol_map.json").read_text())
ENSEMBL_TO_SYMBOL = {v["id"]: k for k, v in ENSEMBL.items()}

PRIMARY_MODULES = [
    "PARP1_axis",
    "parthanatos",
    "IFN_inducible_PARPs",
    "DNA_damage_repair",
    "innate_ISG",
    "inflammation_NFkB",
    "apoptosis",
    "pyroptosis",
    "necroptosis",
]
LINEAGE_MODULES = ["T_cell", "B_cell", "neutrophil", "monocyte", "NK_cell"]


def parse_characteristics(series: pd.Series) -> pd.DataFrame:
    rows = []
    for text in series.fillna(""):
        row = {}
        for part in str(text).split(" || "):
            if ":" in part:
                key, value = part.split(":", 1)
                row[key.strip()] = value.strip()
        rows.append(row)
    return pd.DataFrame(rows)


def deseq_size_factors(counts: pd.DataFrame) -> pd.Series:
    values = counts.astype(float)
    positive = (values > 0).all(axis=1)
    usable = values.loc[positive]
    if len(usable) < 100:
        # Sparse matrices still need a stable normalization factor.
        usable = values.loc[(values > 0).sum(axis=1) >= max(2, values.shape[1] // 2)]
    log_geo = np.log(usable).mean(axis=1)
    ratios = usable.div(np.exp(log_geo), axis=0)
    factors = ratios.median(axis=0)
    factors = factors / np.exp(np.mean(np.log(factors)))
    return factors


def normalize_counts(counts: pd.DataFrame) -> tuple[pd.DataFrame, pd.Series]:
    factors = deseq_size_factors(counts)
    log_expr = np.log2(counts.astype(float).div(factors, axis=1) + 1.0)
    return log_expr, factors


def resolve_rows(log_expr: pd.DataFrame, genes: list[str], ensembl_input: bool) -> list[str]:
    rows = []
    index = set(log_expr.index.astype(str))
    for gene in genes:
        candidates = ALIASES.get(gene, [gene])
        if ensembl_input:
            candidates = [ENSEMBL.get(candidate, {}).get("id") for candidate in candidates]
        found = next((candidate for candidate in candidates if candidate in index), None)
        if found is not None:
            rows.append(found)
    return rows


def module_scores(log_expr: pd.DataFrame, sample_ids: list[str], ensembl_input: bool) -> tuple[pd.DataFrame, dict]:
    subset = log_expr.loc[:, sample_ids]
    scores = pd.DataFrame(index=sample_ids)
    coverage = {}
    for module, genes in GENE_SETS.items():
        rows = resolve_rows(subset, genes, ensembl_input)
        coverage[module] = {
            "requested": len(genes),
            "present": len(rows),
            "fraction": len(rows) / len(genes),
            "genes": [ENSEMBL_TO_SYMBOL.get(r, r) if ensembl_input else r for r in rows],
        }
        if len(rows) < 3 or len(rows) / len(genes) < 0.7:
            scores[module] = np.nan
            continue
        block = subset.loc[rows].T
        std = block.std(axis=0, ddof=1).replace(0, np.nan)
        z = (block - block.mean(axis=0)).div(std, axis=1)
        scores[module] = z.mean(axis=1)
    return scores, coverage


def bh_fdr(values: pd.Series) -> pd.Series:
    result = pd.Series(np.nan, index=values.index, dtype=float)
    valid = values.dropna().sort_values()
    if valid.empty:
        return result
    m = len(valid)
    ranks = np.arange(1, m + 1)
    adjusted = valid.to_numpy() * m / ranks
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    result.loc[valid.index] = np.clip(adjusted, 0, 1)
    return result


def design_matrix(group: pd.Series, covariates: pd.DataFrame | None) -> pd.DataFrame:
    x = pd.DataFrame({"intercept": 1.0, "group": group.astype(float)}, index=group.index)
    if covariates is not None and not covariates.empty:
        cov = covariates.copy()
        for column in cov.columns:
            if pd.api.types.is_numeric_dtype(cov[column]):
                cov[column] = pd.to_numeric(cov[column], errors="coerce")
            else:
                cov[column] = cov[column].astype("category")
        cov = pd.get_dummies(cov, drop_first=True, dummy_na=False, dtype=float)
        cov = cov.drop(columns=[c for c in cov.columns if cov[c].nunique() < 2], errors="ignore")
        x = pd.concat([x, cov], axis=1)
    return x


def fit_contrast(y: pd.Series, group: pd.Series, covariates: pd.DataFrame | None = None,
                 cluster: pd.Series | None = None) -> dict:
    data = pd.concat([y.rename("y"), group.rename("group")], axis=1)
    if covariates is not None and not covariates.empty:
        data = pd.concat([data, covariates], axis=1)
    if cluster is not None:
        data["_cluster"] = cluster
    data = data.dropna()
    x = design_matrix(data["group"], data.drop(columns=["y", "group", "_cluster"], errors="ignore"))
    # Remove rank-deficient columns, if any.
    keep = ["intercept", "group"]
    for column in x.columns:
        if column not in keep and np.linalg.matrix_rank(x[keep + [column]].to_numpy()) == len(keep + [column]):
            keep.append(column)
    x = x[keep]
    if cluster is None:
        fit = sm.OLS(data["y"], x).fit(cov_type="HC3")
    else:
        fit = sm.OLS(data["y"], x).fit(
            cov_type="cluster", cov_kwds={"groups": data["_cluster"], "use_correction": True}
        )
    ci = fit.conf_int().loc["group"]
    return {
        "effect": float(fit.params["group"]),
        "se": float(fit.bse["group"]),
        "ci_low": float(ci.iloc[0]),
        "ci_high": float(ci.iloc[1]),
        "p": float(fit.pvalues["group"]),
        "n": int(fit.nobs),
        "n_group1": int((data["group"] == 1).sum()) if data["group"].nunique() == 2 else np.nan,
        "n_group0": int((data["group"] == 0).sum()) if data["group"].nunique() == 2 else np.nan,
    }


def mann_whitney(y: pd.Series, group: pd.Series) -> float:
    data = pd.concat([y, group], axis=1).dropna()
    one = data.loc[data.iloc[:, 1] == 1, data.columns[0]]
    zero = data.loc[data.iloc[:, 1] == 0, data.columns[0]]
    if len(one) < 2 or len(zero) < 2:
        return np.nan
    return float(stats.mannwhitneyu(one, zero, alternative="two-sided").pvalue)


def load_gse157103():
    counts = pd.read_csv(RAW / "GSE157103_genes.ec.tsv.gz", sep="\t", index_col=0)
    counts.index = counts.index.astype(str).str.strip('"')
    meta = pd.read_csv(META / "GSE157103" / "samples.csv")
    chars = parse_characteristics(meta["!Sample_characteristics_ch1"])
    meta = pd.concat([meta, chars], axis=1)
    meta["count_id"] = meta["!Sample_description"].str.split(" || ", regex=False).str[0]
    meta = meta.set_index("count_id")
    counts = counts.loc[:, meta.index]
    return counts, meta


def load_gse171110():
    path = RAW / "GSE171110_Data_RNAseq_raw_counts_geo.txt.gz"
    with gzip.open(path, "rt") as handle:
        columns = handle.readline().rstrip("\n").split("\t")
    counts = pd.read_csv(path, sep="\t", skiprows=3, header=None, names=columns, index_col=0)
    meta = pd.read_csv(META / "GSE171110" / "samples.csv")
    chars = parse_characteristics(meta["!Sample_characteristics_ch1"])
    meta = pd.concat([meta, chars], axis=1)
    meta["count_id"] = meta["!Sample_title"].str.split().str[0]
    meta = meta.set_index("count_id")
    counts = counts.loc[:, meta.index]
    return counts, meta


def load_gse152418():
    counts = pd.read_csv(RAW / "GSE152418_p20047_Study1_RawCounts.txt.gz", sep="\t", index_col=0)
    counts.index = counts.index.astype(str)
    meta = pd.read_csv(META / "GSE152418" / "samples.csv")
    chars = parse_characteristics(meta["!Sample_characteristics_ch1"])
    meta = pd.concat([meta, chars], axis=1)
    meta["count_id"] = meta["!Sample_title"]
    meta = meta.set_index("count_id")
    counts = counts.loc[:, meta.index]
    return counts, meta


def load_gse179627():
    counts = pd.read_csv(RAW / "GSE179627_gene_reads_count.txt.gz", sep="\t", index_col=0)
    counts = counts.drop(columns=[c for c in ["description", "gene_biotype", "X4"] if c in counts.columns])
    meta = pd.read_csv(META / "GSE179627" / "samples.csv")
    chars = parse_characteristics(meta["!Sample_characteristics_ch1"])
    meta = pd.concat([meta, chars], axis=1)
    meta["count_id"] = (
        meta["!Sample_title"].str.split(",", n=1).str[1].str.strip().str.replace("-", "_", regex=False)
    )
    meta = meta.set_index("count_id")
    counts = counts.loc[:, meta.index]
    return counts, meta


def load_gse147507():
    counts = pd.read_csv(RAW / "GSE147507_RawReadCounts_Human.tsv.gz", sep="\t", index_col=0)
    counts.index = counts.index.astype(str)
    meta = pd.read_csv(META / "GSE147507" / "samples.csv")
    meta = meta[meta["matrix_file"].str.contains("GPL18573")].copy()
    meta["count_id"] = meta["!Sample_title"]
    meta = meta.set_index("count_id")
    counts = counts.loc[:, meta.index]
    return counts, meta


def add_result(rows, cohort, contrast, outcome, result, mw_p=np.nan, adjustment="none"):
    row = {"cohort": cohort, "contrast": contrast, "outcome": outcome,
           "adjustment": adjustment, "mannwhitney_p": mw_p}
    row.update(result)
    rows.append(row)


def analyze_patient(cohort, counts, meta, group, contrast, covariates, cluster=None,
                    ensembl_input=False, lineage_modules=None):
    log_expr, factors = normalize_counts(counts.loc[:, group.index])
    scores, coverage = module_scores(log_expr, list(group.index), ensembl_input)
    parp_row = resolve_rows(log_expr, ["PARP1"], ensembl_input)[0]
    outcomes = {"PARP1_log2_expression": log_expr.loc[parp_row, group.index]}
    for module in PRIMARY_MODULES:
        outcomes[module] = scores[module]

    parp_rows, module_rows = [], []
    for outcome, values in outcomes.items():
        base = fit_contrast(values, group, covariates, cluster)
        mw = mann_whitney(values, group) if group.nunique() == 2 else np.nan
        target = parp_rows if outcome == "PARP1_log2_expression" else module_rows
        row = {"cohort": cohort, "contrast": contrast, "outcome": outcome,
               "adjustment": "prespecified", "mannwhitney_p": mw}
        row.update(base)
        target.append(row)
        if lineage_modules:
            lineage_cov = pd.concat([covariates, scores[lineage_modules]], axis=1) if covariates is not None else scores[lineage_modules]
            adjusted = fit_contrast(values, group, lineage_cov, cluster)
            row = {"cohort": cohort, "contrast": contrast, "outcome": outcome,
                   "adjustment": "prespecified+lineage_scores", "mannwhitney_p": mw}
            row.update(adjusted)
            target.append(row)
    return parp_rows, module_rows, scores, coverage, factors, log_expr


def main():
    all_parp, all_modules, all_genes, correlations, qc, coverage_all = [], [], [], [], [], []

    # GSE157103: whole-blood leukocytes, COVID vs non-COVID and ICU vs non-ICU.
    counts, meta = load_gse157103()
    qc.append({"cohort": "GSE157103", "genes": counts.shape[0], "samples": counts.shape[1],
               "min_library": float(counts.sum().min()), "median_library": float(counts.sum().median())})
    meta["age_num"] = pd.to_numeric(meta["age (years)"], errors="coerce")
    meta["sex_cat"] = meta["Sex"].fillna("unknown")
    # Complete cases for the adjusted primary models.
    keep = meta.index[meta["age_num"].notna() & meta["sex_cat"].isin(["male", "female"])]
    group = (meta.loc[keep, "disease state"] == "COVID-19").astype(int)
    cov = meta.loc[keep, ["age_num", "sex_cat"]]
    p_rows, m_rows, scores, coverage, factors, log_expr = analyze_patient(
        "GSE157103", counts, meta.loc[keep], group, "COVID-19_vs_non-COVID", cov,
        lineage_modules=LINEAGE_MODULES)
    all_parp += p_rows; all_modules += m_rows; coverage_all.append({"cohort": "GSE157103", "contrast": "COVID-19_vs_non-COVID", **coverage})

    covid = meta[(meta["disease state"] == "COVID-19") & meta["age_num"].notna() & meta["sex_cat"].isin(["male", "female"])]
    group = (covid["icu"] == "yes").astype(int)
    cov = covid[["age_num", "sex_cat"]]
    p_rows, m_rows, scores_icu, coverage, factors, log_expr_icu = analyze_patient(
        "GSE157103", counts, meta.loc[covid.index], group, "ICU_vs_non-ICU_within_COVID", cov,
        lineage_modules=LINEAGE_MODULES)
    all_parp += p_rows; all_modules += m_rows; coverage_all.append({"cohort": "GSE157103", "contrast": "ICU_vs_non-ICU_within_COVID", **coverage})

    # Clinical associations among COVID-19 cases (unadjusted, Spearman).
    covid_all = meta[meta["disease state"] == "COVID-19"].copy()
    log_all, _ = normalize_counts(counts.loc[:, covid_all.index])
    parp = log_all.loc[resolve_rows(log_all, ["PARP1"], False)[0], covid_all.index]
    for field in ["crp (mg/l)", "ferritin (ng/ml)", "ddimer (mg/l_feu)", "sofa", "apacheii",
                  "hospital-free days post 45 day followup (days)", "ventilator-free days"]:
        values = pd.to_numeric(covid_all[field], errors="coerce")
        data = pd.concat([parp.rename("PARP1"), values.rename("clinical")], axis=1).dropna()
        rho, p = stats.spearmanr(data["PARP1"], data["clinical"])
        correlations.append({"cohort": "GSE157103", "clinical_variable": field, "outcome": "PARP1_log2_expression",
                             "spearman_rho": rho, "p": p, "n": len(data)})

    # GSE171110: severe COVID-19 whole blood vs healthy donors.
    counts, meta = load_gse171110()
    qc.append({"cohort": "GSE171110", "genes": counts.shape[0], "samples": counts.shape[1],
               "min_library": float(counts.sum().min()), "median_library": float(counts.sum().median())})
    group = (meta["status"] == "Severe Covid-19").astype(int)
    p_rows, m_rows, scores, coverage, factors, log_expr = analyze_patient(
        "GSE171110", counts, meta, group, "severe_COVID-19_vs_healthy", None,
        lineage_modules=LINEAGE_MODULES)
    all_parp += p_rows; all_modules += m_rows; coverage_all.append({"cohort": "GSE171110", "contrast": "severe_COVID-19_vs_healthy", **coverage})

    # GSE152418: acute COVID-19 PBMC vs healthy, clustered by donor.
    counts, meta = load_gse152418()
    qc.append({"cohort": "GSE152418", "genes": counts.shape[0], "samples": counts.shape[1],
               "min_library": float(counts.sum().min()), "median_library": float(counts.sum().median())})
    selected = meta[meta["disease state"].isin(["COVID-19", "Healthy"])].copy()
    selected["donor"] = selected["!Sample_title"].str.extract(r"(?i)nCoV0*(\d+)", expand=False).fillna(selected["!Sample_title"])
    group = (selected["disease state"] == "COVID-19").astype(int)
    cov = selected[["gender"]]
    p_rows, m_rows, scores, coverage, factors, log_expr = analyze_patient(
        "GSE152418", counts, selected, group, "acute_COVID-19_vs_healthy_PBMC", cov,
        cluster=selected["donor"], ensembl_input=True,
        lineage_modules=["T_cell", "B_cell", "monocyte", "NK_cell"])
    all_parp += p_rows; all_modules += m_rows; coverage_all.append({"cohort": "GSE152418", "contrast": "acute_COVID-19_vs_healthy_PBMC", **coverage})

    acute = selected[selected["disease state"] == "COVID-19"].copy()
    severity_map = {"Moderate": 1, "Severe": 2, "ICU": 3}
    acute["severity_num"] = acute["severity"].map(severity_map)
    acute = acute[acute["severity_num"].notna()]
    group = acute["severity_num"].astype(float)
    p_rows, m_rows, scores, coverage, factors, log_expr = analyze_patient(
        "GSE152418", counts, acute, group, "severity_ordinal_within_acute_COVID", acute[["gender"]],
        cluster=acute["donor"], ensembl_input=True,
        lineage_modules=["T_cell", "B_cell", "monocyte", "NK_cell"])
    all_parp += p_rows; all_modules += m_rows; coverage_all.append({"cohort": "GSE152418", "contrast": "severity_ordinal_within_acute_COVID", **coverage})

    # GSE179627: symptomatic PBMC vs uninfected controls.
    counts, meta = load_gse179627()
    qc.append({"cohort": "GSE179627", "genes": counts.shape[0], "samples": counts.shape[1],
               "min_library": float(counts.sum().min()), "median_library": float(counts.sum().median())})
    selected = meta[meta["immune response"].isin(["symptomatic", "uninfected"])].copy()
    selected["age_num"] = pd.to_numeric(selected["age"], errors="coerce")
    selected = selected[selected["age_num"].notna()]
    group = (selected["immune response"] == "symptomatic").astype(int)
    cov = selected[["age_num", "Sex"]]
    p_rows, m_rows, scores, coverage, factors, log_expr = analyze_patient(
        "GSE179627", counts, selected, group, "symptomatic_COVID-19_vs_uninfected_PBMC", cov,
        lineage_modules=["T_cell", "B_cell", "monocyte", "NK_cell"])
    all_parp += p_rows; all_modules += m_rows; coverage_all.append({"cohort": "GSE179627", "contrast": "symptomatic_COVID-19_vs_uninfected_PBMC", **coverage})

    # GSE147507: controlled SARS-CoV-2 infection and other-virus controls.
    counts, meta = load_gse147507()
    qc.append({"cohort": "GSE147507", "genes": counts.shape[0], "samples": counts.shape[1],
               "min_library": float(counts.sum().min()), "median_library": float(counts.sum().median())})
    contrasts = {
        "NHBE_SARS-CoV-2_vs_mock": (r"^Series1_NHBE_(Mock|SARS-CoV-2)_[123]$", "SARS-CoV-2"),
        "A549-ACE2_SARS-CoV-2_vs_mock_series6": (r"^Series6_A549-ACE2_(Mock|SARS-CoV-2)_[123]$", "SARS-CoV-2"),
        "Calu3_SARS-CoV-2_vs_mock": (r"^Series7_Calu3_(Mock|SARS-CoV-2)_[123]$", "SARS-CoV-2"),
        "A549-ACE2_SARS-CoV-2_vs_mock_series16": (r"^Series16_A549-ACE2_(Mock|SARS-CoV-2)_[123]$", "SARS-CoV-2"),
        "NHBE_IAV_vs_mock": (r"^Series9_NHBE_(Mock|IAV)_[1234]$", "IAV"),
        "A549_RSV_vs_mock": (r"^Series8_A549_(Mock|RSV)_[123]$", "RSV"),
        "A549_HPIV3_vs_mock": (r"^Series8_A549_(Mock|HPIV3)_[123]$", "HPIV3"),
    }
    for contrast, (pattern, positive) in contrasts.items():
        selected = meta[meta.index.str.contains(pattern, regex=True)].copy()
        group = selected.index.str.contains(positive, regex=False).astype(int)
        group = pd.Series(group, index=selected.index)
        p_rows, m_rows, scores, coverage, factors, log_expr = analyze_patient(
            "GSE147507", counts, selected, group, contrast, None)
        all_parp += p_rows; all_modules += m_rows; coverage_all.append({"cohort": "GSE147507", "contrast": contrast, **coverage})

    parp = pd.DataFrame(all_parp)
    modules = pd.DataFrame(all_modules)
    # Multiplicity is controlled over all prespecified outcome tests at each adjustment level.
    for frame in [parp, modules]:
        frame["fdr_bh"] = np.nan
        for adjustment, idx in frame.groupby("adjustment").groups.items():
            frame.loc[idx, "fdr_bh"] = bh_fdr(frame.loc[idx, "p"])
    correlations = pd.DataFrame(correlations)
    correlations["fdr_bh"] = bh_fdr(correlations["p"])

    parp.to_csv(OUT / "parp1_contrasts.csv", index=False)
    modules.to_csv(OUT / "module_contrasts.csv", index=False)
    correlations.to_csv(OUT / "clinical_correlations.csv", index=False)
    pd.DataFrame(qc).to_csv(OUT / "cohort_qc.csv", index=False)
    (OUT / "module_coverage.json").write_text(json.dumps(coverage_all, indent=1))

    print("PARP1 contrasts")
    print(parp.to_string(index=False))
    print("\nModule contrasts")
    print(modules.to_string(index=False))
    print("\nClinical correlations")
    print(correlations.to_string(index=False))
    print("\nQC")
    print(pd.DataFrame(qc).to_string(index=False))


if __name__ == "__main__":
    main()
