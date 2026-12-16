#!/usr/bin/env python3
"""Negative-binomial CRISPR screen analysis with control-calibrated gene scores.

Each input JSON file describes one count matrix and one or more contrasts.
Guide-level dispersion and Wald statistics are estimated with PyDESeq2.  Gene
scores are Stouffer combinations of guide Wald statistics.  Their null
distribution is estimated by repeatedly drawing equally sized groups from
negative-control guides in the same contrast, which preserves the screen's
count distribution and guide multiplicity.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


NULL_DRAWS = 1_000_000
MIN_BASE_MEAN = 10.0
MIN_GUIDES = 2
SEED = 20201215


def bh_adjust(pvalues: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjustment, preserving NaN positions."""
    p = np.asarray(pvalues, dtype=float)
    out = np.full(p.shape, np.nan)
    valid = np.isfinite(p)
    pv = p[valid]
    if pv.size == 0:
        return out
    order = np.argsort(pv)
    ranked = pv[order]
    q = ranked * pv.size / np.arange(1, pv.size + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0, 1)
    restored = np.empty_like(q)
    restored[order] = q
    out[valid] = restored
    return out


def control_mask(genes: pd.Series, rule: dict) -> pd.Series:
    labels = genes.astype(str)
    if rule["type"] == "isin":
        return labels.isin(rule["values"])
    if rule["type"] == "regex":
        return labels.str.contains(rule["pattern"], regex=True, na=False)
    raise ValueError(f"Unknown control rule: {rule}")


def summarize_genes(
    guide: pd.DataFrame,
    contrast_name: str,
    rng: np.random.Generator,
) -> tuple[pd.DataFrame, dict]:
    usable = guide[
        guide["stat"].notna()
        & guide["log2FoldChange"].notna()
        & (guide["baseMean"] >= MIN_BASE_MEAN)
    ].copy()
    controls = usable[usable["is_control"]]
    if len(controls) < 20:
        raise RuntimeError(
            f"{contrast_name}: only {len(controls)} usable negative-control guides"
        )

    genes = usable[~usable["is_control"]]
    grouped = genes.groupby("gene", sort=True)
    summary = grouped.agg(
        n_guides_total=("guide", "size"),
        n_guides_used=("guide", "size"),
        mean_log2fc=("log2FoldChange", "mean"),
        median_log2fc=("log2FoldChange", "median"),
        mean_stat=("stat", "mean"),
        stouffer_z=("stat", lambda x: float(x.sum() / math.sqrt(len(x)))),
        n_positive_log2fc=("log2FoldChange", lambda x: int((x > 0).sum())),
        n_guide_p_lt_0_05=("pvalue", lambda x: int((x < 0.05).sum())),
        min_guide_p=("pvalue", "min"),
    )
    total_counts = guide[~guide["is_control"]].groupby("gene").size()
    summary["n_guides_total"] = total_counts.reindex(summary.index).fillna(0).astype(int)
    summary = summary[summary["n_guides_used"] >= MIN_GUIDES].copy()

    control_stats = controls["stat"].to_numpy(dtype=float)
    null_cache: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    for k in sorted(summary["n_guides_used"].unique()):
        k = int(k)
        draws = rng.choice(
            control_stats,
            size=(NULL_DRAWS, k),
            replace=True,
        ).sum(axis=1) / math.sqrt(k)
        null_cache[k] = (np.sort(draws), np.sort(np.abs(draws)))

    p_pos = np.empty(len(summary))
    p_neg = np.empty(len(summary))
    p_two = np.empty(len(summary))
    for k, idx in summary.groupby("n_guides_used").groups.items():
        positions = summary.index.get_indexer(idx)
        observed = summary.loc[idx, "stouffer_z"].to_numpy(dtype=float)
        signed, absolute = null_cache[int(k)]
        p_pos[positions] = (
            1 + len(signed) - np.searchsorted(signed, observed, side="left")
        ) / (len(signed) + 1)
        p_neg[positions] = (
            1 + np.searchsorted(signed, observed, side="right")
        ) / (len(signed) + 1)
        p_two[positions] = (
            1 + len(absolute) - np.searchsorted(absolute, np.abs(observed), side="left")
        ) / (len(absolute) + 1)

    summary["p_positive"] = p_pos
    summary["p_negative"] = p_neg
    summary["p_two_sided"] = p_two
    summary["q_positive"] = bh_adjust(p_pos)
    summary["q_two_sided"] = bh_adjust(p_two)
    summary["rank_positive"] = (
        summary["stouffer_z"].rank(method="min", ascending=False).astype(int)
    )
    summary["percentile_positive"] = (
        100 * (len(summary) - summary["rank_positive"] + 1) / len(summary)
    )
    summary.insert(0, "contrast", contrast_name)
    summary.index.name = "gene"
    diagnostics = {
        "contrast": contrast_name,
        "genes_tested": int(len(summary)),
        "usable_control_guides": int(len(controls)),
        "control_stat_mean": float(control_stats.mean()),
        "control_stat_sd": float(control_stats.std(ddof=1)),
        "null_draws_per_guide_count": NULL_DRAWS,
        "min_base_mean": MIN_BASE_MEAN,
    }
    return summary.reset_index(), diagnostics


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("config", type=Path)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--n-cpus", type=int, default=2)
    args = parser.parse_args()

    config = json.loads(args.config.read_text())
    args.outdir.mkdir(parents=True, exist_ok=True)
    counts_all = pd.read_csv(config["file"], sep="\t")
    id_col = config["id_col"]
    gene_col = config["gene_col"]
    if counts_all[id_col].duplicated().any():
        raise RuntimeError(f"Duplicate guide IDs in {config['file']}")

    sample_to_condition = {}
    for condition, samples in config["conditions"].items():
        for sample in samples:
            if sample in sample_to_condition:
                raise RuntimeError(f"Duplicate sample assignment: {sample}")
            sample_to_condition[sample] = condition
    samples = list(sample_to_condition)
    missing = set(samples) - set(counts_all.columns)
    if missing:
        raise RuntimeError(f"Missing count columns: {sorted(missing)}")

    counts = counts_all.set_index(id_col)[samples].T.astype(int)
    metadata = pd.DataFrame(
        {"condition": [sample_to_condition[s] for s in samples]},
        index=samples,
    )
    gene_map = counts_all.set_index(id_col)[gene_col].astype(str)
    is_control = control_mask(gene_map, config["control_rule"])

    started = time.time()
    dds = DeseqDataSet(
        counts=counts,
        metadata=metadata,
        design="~condition",
        refit_cooks=True,
        n_cpus=args.n_cpus,
        quiet=True,
    )
    dds.deseq2()
    fit_seconds = time.time() - started

    run_log = {
        "config": str(args.config),
        "fit_seconds": fit_seconds,
        "samples": sample_to_condition,
        "n_guides": int(counts.shape[1]),
        "n_control_guides": int(is_control.sum()),
        "size_factors": {
            sample: float(value)
            for sample, value in zip(samples, dds.obs["size_factors"].to_numpy())
        },
        "contrasts": [],
    }
    rng = np.random.default_rng(SEED)

    for contrast in config["contrasts"]:
        numerator = contrast["numerator"]
        denominator = contrast["denominator"]
        name = contrast["name"]
        stats = DeseqStats(
            dds,
            contrast=["condition", numerator, denominator],
            cooks_filter=True,
            independent_filter=True,
            n_cpus=args.n_cpus,
            quiet=True,
        )
        stats.summary()
        result = stats.results_df.copy()
        result.index.name = "guide"
        result = result.reset_index()
        result.insert(1, "gene", gene_map.reindex(result["guide"]).to_numpy())
        result.insert(2, "is_control", is_control.reindex(result["guide"]).to_numpy())
        result.insert(0, "contrast", name)
        guide_path = args.outdir / f"{name}_guides.csv.gz"
        result.to_csv(guide_path, index=False, compression="gzip")

        gene_summary, diagnostics = summarize_genes(result, name, rng)
        gene_path = args.outdir / f"{name}_genes.csv.gz"
        gene_summary.to_csv(gene_path, index=False, compression="gzip")
        diagnostics["guide_results"] = str(guide_path)
        diagnostics["gene_results"] = str(gene_path)
        run_log["contrasts"].append(diagnostics)
        print(json.dumps(diagnostics, sort_keys=True), flush=True)

    run_log["total_seconds"] = time.time() - started
    (args.outdir / f"{config['name']}_run.json").write_text(
        json.dumps(run_log, indent=2, sort_keys=True)
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
