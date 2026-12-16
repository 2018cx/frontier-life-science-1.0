#!/usr/bin/env python3
"""Single-causal-variant Wakefield fine-mapping of the CGRP-pathway loci.

This is an approximate Bayesian fine-mapping analysis.  It uses summary-effect
sizes and standard errors, assumes one causal variant per 2 Mb window, and does
not model LD.  The credible-set size is therefore a lower bound on uncertainty
when the lead signal is taggable.
"""
import math
import os

import numpy as np
import pandas as pd

ROOT = "/app/analysis"
OUT = f"{ROOT}/results"
os.makedirs(OUT, exist_ok=True)

GENES = {
    "CALCA": (14966622, 14972357),
    "CALCRL": (187341946, 187448506),
    "RAMP1": (237858893, 237923438),
}


def log_abf(beta, se, prior_variance):
    v = se ** 2
    return 0.5 * np.log(v / (v + prior_variance)) + 0.5 * (
        beta ** 2 / v
    ) * prior_variance / (v + prior_variance)


def credible_set(frame, prior_variance=0.04, level=0.95):
    work = frame.dropna(subset=["beta", "se"]).copy()
    work = work[(work["se"] > 0) & np.isfinite(work["beta"]) & np.isfinite(work["se"])]
    work["log_abf"] = log_abf(work["beta"].to_numpy(), work["se"].to_numpy(), prior_variance)
    maximum = work["log_abf"].max()
    work["posterior"] = np.exp(work["log_abf"] - maximum)
    work["posterior"] /= work["posterior"].sum()
    work = work.sort_values(["posterior", "p_value"], ascending=[False, True]).reset_index(drop=True)
    work["cumulative_posterior"] = work["posterior"].cumsum()
    cutoff_index = int(np.searchsorted(work["cumulative_posterior"].to_numpy(), level, side="left"))
    work["in_95_credible_set"] = work.index <= cutoff_index
    return work


all_standardized = pd.read_csv(f"{OUT}/all_cgrp_loci.standardized.tsv.gz", sep="\t")
meta = pd.read_csv(f"{OUT}/MVP_UKB_meta.all.tsv.gz", sep="\t")

sources = {}
for accession in ["GCST90671940", "GCST90475837"]:
    for gene in GENES:
        frame = all_standardized[
            (all_standardized["accession"] == accession)
            & (all_standardized["gene"] == gene)
        ].copy()
        frame = frame.rename(columns={"log_or": "beta"})
        frame["p_value"] = frame["p"]
        sources[(accession, gene)] = frame
for gene in GENES:
    frame = meta[meta["gene"] == gene].copy()
    frame = frame.rename(columns={"beta_meta": "beta", "se_meta": "se"})
    frame["accession"] = "MVP_UKB_fixed_meta"
    frame["p_value"] = frame["p_meta"]
    sources[("MVP_UKB_fixed_meta", gene)] = frame

summary_rows = []
credible_rows = []
for (source, gene), frame in sources.items():
    start, end = GENES[gene]
    frame["in_gene"] = frame["pos"].between(start, end)
    for prior_variance in [0.01, 0.04, 0.1]:
        result = credible_set(frame, prior_variance=prior_variance)
        cs = result[result["in_95_credible_set"]]
        lead = result.iloc[0]
        gene_variants = result[result["in_gene"]]
        summary_rows.append(
            {
                "source": source,
                "gene": gene,
                "prior_variance_log_OR": prior_variance,
                "n_variants": len(result),
                "lead_rsid": lead["rsid"],
                "lead_pos": int(lead["pos"]),
                "lead_p": lead["p_value"],
                "lead_posterior": lead["posterior"],
                "credible_set_95_size": len(cs),
                "credible_set_contains_gene_body_variant": bool(cs["in_gene"].any()),
                "credible_set_gene_body_variants": int(cs["in_gene"].sum()),
                "max_gene_body_posterior": gene_variants["posterior"].max() if len(gene_variants) else np.nan,
                "max_gene_body_rsid": gene_variants.iloc[0]["rsid"] if len(gene_variants) else None,
                "max_gene_body_p": gene_variants.iloc[0]["p_value"] if len(gene_variants) else np.nan,
            }
        )
        if prior_variance == 0.04:
            for _, row in cs.iterrows():
                credible_rows.append(
                    {
                        "source": source,
                        "gene": gene,
                        "rsid": row["rsid"],
                        "pos": int(row["pos"]),
                        "p": row["p_value"],
                        "beta_log_OR": row["beta"],
                        "se": row["se"],
                        "posterior": row["posterior"],
                        "cumulative_posterior": row["cumulative_posterior"],
                        "in_gene": bool(row["in_gene"]),
                    }
                )

summary = pd.DataFrame(summary_rows)
credible = pd.DataFrame(credible_rows)
summary.to_csv(f"{OUT}/wakefield_finemap_summary.tsv", sep="\t", index=False)
credible.to_csv(f"{OUT}/wakefield_credible_sets_W0.04.tsv.gz", sep="\t", index=False, compression="gzip")

show = summary[(summary["prior_variance_log_OR"] == 0.04)]
print(show.to_string(index=False))
