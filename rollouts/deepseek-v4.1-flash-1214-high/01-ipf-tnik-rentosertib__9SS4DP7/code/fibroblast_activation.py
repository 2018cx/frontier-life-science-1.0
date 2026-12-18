#!/usr/bin/env python3
"""TNIK and activation programs in deposited primary human lung fibroblasts."""

from __future__ import annotations

from pathlib import Path
import json

import anndata as ad
from itertools import combinations
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf


ROOT = Path("/app")
H5AD = ROOT / "data" / "disease" / "GSE328392_raw.h5ad"
OUT = ROOT / "analysis" / "fibroblast_activation_results.json"

COLLAGEN = ["COL1A1", "COL1A2", "COL3A1", "COL5A1", "COL8A1"]
MYOFIBROBLAST = ["ACTA2", "TAGLN", "MYL9", "TNS1", "TYMP"]
MATRIX = ["FN1", "POSTN", "TNC", "CCN2", "COMP", "FAP", "THBS1", "LOX"]
ALL_MARKERS = COLLAGEN + MYOFIBROBLAST + MATRIX


def sparse_columns(adata: ad.AnnData, genes: list[str]) -> pd.DataFrame:
    missing = sorted(set(genes) - set(adata.var_names))
    if missing:
        raise KeyError(missing)
    idx = [adata.var_names.get_loc(g) for g in genes]
    values = adata.X[:, idx].toarray()
    frame = pd.DataFrame(values, index=adata.obs_names, columns=genes)
    # The community-deposited "raw" h5ad retains fractional count-scale
    # estimates, so retain the values rather than rounding them.
    return frame


def summarize(x):
    x = np.asarray(x, dtype=float)
    q = np.quantile(x, [0.25, 0.5, 0.75])
    return {
        "n": len(x),
        "mean": float(x.mean()),
        "sd": float(x.std(ddof=1)),
        "median": float(q[1]),
        "q1": float(q[0]),
        "q3": float(q[2]),
    }


def main():
    adata = ad.read_h5ad(H5AD)
    # This file is the deposited raw-count h5ad. Its values are count-scale;
    # some are fractional due upstream estimation, so retain them unchanged.
    counts = sparse_columns(adata, ["TNIK"] + ALL_MARKERS)
    library = np.asarray(adata.X.sum(axis=1)).ravel()
    log2cpm = np.log2(counts.div(library, axis=0) * 1e6 + 1.0)
    obs = adata.obs[
        [
            "alembic_dataset",
            "cell_state",
            "sags_cell_line",
            "grouping_string",
            "vendor_study_id",
            "treatment_1_name",
        ]
    ].copy()
    obs["library_size"] = library

    # The original untreated cultures contain 8 normal and 8 IPF cell lines.
    # Exclude the later time-course experiments, which repeat a subset of lines.
    keep = obs.alembic_dataset.eq("buck_ipf_fibro") & obs.cell_state.isin(
        ["proliferating", "senescent"]
    )
    x = pd.concat([obs.loc[keep], log2cpm.loc[keep]], axis=1).copy()
    x["is_ipf"] = (x.sags_cell_line == "IPF").astype(int)
    x["is_senescent"] = (x.cell_state == "senescent").astype(int)
    x["tnik"] = x["TNIK"]

    baseline_idx = x.index[x.is_senescent.eq(0)]
    # Standardize each marker across baseline cultures before averaging, so
    # high-abundance collagens do not dominate the composite.
    zbase = (x.loc[baseline_idx, ALL_MARKERS] - x.loc[baseline_idx, ALL_MARKERS].mean()) / x.loc[
        baseline_idx, ALL_MARKERS
    ].std(ddof=1)
    x.loc[baseline_idx, "activation_score"] = zbase.mean(axis=1)

    # For the paired state comparison, standardize each marker across all 32
    # untreated cultures and average within each biological cell line.
    zall = (x[ALL_MARKERS] - x[ALL_MARKERS].mean()) / x[ALL_MARKERS].std(ddof=1)
    x["activation_score_all"] = zall.mean(axis=1)

    base = x.loc[baseline_idx].copy()
    ipf = base.loc[base.is_ipf.eq(1), "tnik"]
    normal = base.loc[base.is_ipf.eq(0), "tnik"]
    welch = stats.ttest_ind(ipf, normal, equal_var=False)
    mw = stats.mannwhitneyu(ipf, normal, alternative="two-sided")
    all_base = base.tnik.to_numpy()
    n_ipf = len(ipf)
    observed = abs(ipf.mean() - normal.mean())
    extreme = 0
    total = 0
    for chosen in combinations(range(len(all_base)), n_ipf):
        mask = np.zeros(len(all_base), dtype=bool)
        mask[np.asarray(chosen)] = True
        diff = abs(all_base[mask].mean() - all_base[~mask].mean())
        extreme += diff >= observed - 1e-12
        total += 1
    permutation_p = extreme / total
    base_fit = smf.ols("tnik ~ activation_score + is_ipf", data=base).fit(cov_type="HC3")
    pear = stats.pearsonr(base.activation_score, base.tnik)
    spear = stats.spearmanr(base.activation_score, base.tnik)

    paired_fit = smf.ols(
        "tnik ~ activation_score_all + is_senescent + C(grouping_string)",
        data=x,
    ).fit(cov_type="cluster", cov_kwds={"groups": x.grouping_string, "use_correction": True})

    # Within-line change from proliferating to irradiated senescent culture.
    delta = (
        x.pivot_table(
            index=["grouping_string", "sags_cell_line", "is_ipf"],
            columns="cell_state",
            values=["tnik", "activation_score_all"],
            aggfunc="mean",
        )
        .dropna()
        .reset_index()
    )
    delta["tnik_change"] = delta[("tnik", "senescent")] - delta[("tnik", "proliferating")]
    delta["score_change"] = (
        delta[("activation_score_all", "senescent")]
        - delta[("activation_score_all", "proliferating")]
    )
    delta.columns = [a if b == "" else f"{a}_{b}" for a, b in delta.columns]
    dp = stats.pearsonr(delta.score_change, delta.tnik_change)
    ds = stats.spearmanr(delta.score_change, delta.tnik_change)
    delta_fit = smf.ols("tnik_change ~ score_change + is_ipf", data=delta).fit(cov_type="HC3")
    delta_fit_unadjusted = smf.ols(
        "tnik_change ~ score_change", data=delta
    ).fit()
    state_ipf = {}
    for state in ["proliferating", "senescent"]:
        z = x.loc[x.cell_state.eq(state)]
        means = z.groupby("is_ipf")["tnik"].mean()
        state_ipf[state] = {
            "IPF_mean": float(means.loc[1]),
            "NORMAL_mean": float(means.loc[0]),
            "IPF_minus_NORMAL_mean": float(means.loc[1] - means.loc[0]),
            "n_lines": int(z.grouping_string.nunique()),
        }

    result = {
        "dataset": "GSE328392",
        "input": "deposited raw-count-scale h5ad; untreated primary lung fibroblasts",
        "baseline_cultures": {
            "n_ipf": int(len(ipf)),
            "n_normal": int(len(normal)),
            "tnik_log2cpm_IPF": summarize(ipf),
            "tnik_log2cpm_NORMAL": summarize(normal),
            "IPF_minus_NORMAL": float(ipf.mean() - normal.mean()),
            "welch_p": float(welch.pvalue),
            "mann_whitney_p": float(mw.pvalue),
            "exact_label_permutation_p_two_sided": float(permutation_p),
        },
        "activation_markers": {
            "collagen": COLLAGEN,
            "myofibroblast_contractile": MYOFIBROBLAST,
            "matrix_remodeling": MATRIX,
        },
        "baseline_tnik_activation_correlation": {
            "pearson_r": float(pear.statistic),
            "pearson_p": float(pear.pvalue),
            "spearman_rho": float(spear.statistic),
            "spearman_p": float(spear.pvalue),
            "adjusted_tnik_per_activation_sd": float(base_fit.params["activation_score"]),
            "se_hc3": float(base_fit.bse["activation_score"]),
            "p": float(base_fit.pvalues["activation_score"]),
        },
        "paired_culture_model": {
            "n_rows": int(paired_fit.nobs),
            "n_lines": int(x.grouping_string.nunique()),
            "tnik_per_activation_sd": float(paired_fit.params["activation_score_all"]),
            "se_cluster_by_line": float(paired_fit.bse["activation_score_all"]),
            "p": float(paired_fit.pvalues["activation_score_all"]),
            "senescence_effect": float(paired_fit.params["is_senescent"]),
            "senescence_p": float(paired_fit.pvalues["is_senescent"]),
        },
        "paired_state_change": {
            "n_lines": int(len(delta)),
            "mean_tnik_change_senescent_minus_proliferating": float(delta.tnik_change.mean()),
            "sd_tnik_change": float(delta.tnik_change.std(ddof=1)),
            "pearson_change_r": float(dp.statistic),
            "pearson_change_p": float(dp.pvalue),
            "spearman_change_rho": float(ds.statistic),
            "spearman_change_p": float(ds.pvalue),
            "adjusted_tnik_change_per_score_change": float(delta_fit.params["score_change"]),
            "se_hc3": float(delta_fit.bse["score_change"]),
            "p": float(delta_fit.pvalues["score_change"]),
            "unadjusted_p": float(delta_fit_unadjusted.pvalues["score_change"]),
        },
        "tnik_by_state_and_diagnosis": state_ipf,
    }
    OUT.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
