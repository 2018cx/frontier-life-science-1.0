#!/usr/bin/env python3
"""Standardize locus rows, summarize associations, and meta-analyze MVP+UKB."""
import glob
import gzip
import json
import math
import os

import numpy as np
import pandas as pd
from scipy import stats

ROOT = "/app/analysis"
LOCI = f"{ROOT}/loci"
OUT = f"{ROOT}/results"
os.makedirs(OUT, exist_ok=True)

GENES = {
    "CALCA": {"chrom": "11", "start": 14966622, "end": 14972357},
    "CALCRL": {"chrom": "2", "start": 187341946, "end": 187448506},
    "RAMP1": {"chrom": "2", "start": 237858893, "end": 237923438},
}

ACCESSIONS = {
    "GCST90000016": {
        "cohort": "GERA+UK Biobank multi-ancestry meta-analysis",
        "effect": "OR",
        "parse": "or_no_se",
    },
    "GCST90671940": {
        "cohort": "UK Biobank self-reported migraine",
        "effect": "log_OR",
        "parse": "beta_se",
    },
    "GCST90475837": {
        "cohort": "Million Veteran Program European migraine PheCode 340",
        "effect": "OR",
        "parse": "or_ci",
    },
}


def num(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return np.nan


def read_locus(accession, gene, path):
    rows = []
    parser = ACCESSIONS[accession]["parse"]
    with gzip.open(path, "rt") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            chrom, pos = fields[0], int(fields[1])
            effect_allele, other_allele = fields[2], fields[3]
            if parser == "or_no_se":
                effect = num(fields[4])  # odds ratio
                se = np.nan
                eaf = np.nan
                p = num(fields[7])
                rsid = fields[8]
            elif parser == "beta_se":
                effect = num(fields[4])  # log odds ratio
                se = num(fields[5])
                eaf = num(fields[6])
                p = num(fields[7])
                rsid = fields[8]
            elif parser == "or_ci":
                effect = num(fields[4])  # odds ratio
                ci_upper, ci_lower = num(fields[9]), num(fields[10])
                if np.isfinite(ci_upper) and np.isfinite(ci_lower) and ci_upper > 0 and ci_lower > 0:
                    se = (math.log(ci_upper) - math.log(ci_lower)) / (2 * 1.959963984540054)
                else:
                    se = np.nan
                eaf = num(fields[6])
                p = num(fields[7])
                rsid = fields[8]
            else:
                raise ValueError(parser)
            log_or = math.log(effect) if parser.startswith("or") and np.isfinite(effect) and effect > 0 else effect
            rows.append(
                {
                    "accession": accession,
                    "gene": gene,
                    "chrom": chrom,
                    "pos": pos,
                    "effect_allele": effect_allele,
                    "other_allele": other_allele,
                    "effect": effect,
                    "log_or": log_or,
                    "se": se,
                    "eaf": eaf,
                    "p": p,
                    "rsid": rsid,
                }
            )
    frame = pd.DataFrame(rows)
    frame = frame.replace([np.inf, -np.inf], np.nan)
    frame = frame.dropna(subset=["p", "log_or"])
    frame = frame[(frame["p"] > 0) & (frame["p"] <= 1)]
    frame["neglog10p"] = -np.log10(frame["p"])
    g = GENES[gene]
    frame["in_gene"] = frame["pos"].between(g["start"], g["end"])
    frame["distance_to_gene"] = np.where(
        frame["pos"] < g["start"], g["start"] - frame["pos"],
        np.where(frame["pos"] > g["end"], frame["pos"] - g["end"], 0)
    )
    return frame


frames = []
for path in sorted(glob.glob(f"{LOCI}/*.raw.tsv.gz")):
    base = os.path.basename(path)
    accession, gene = base.split(".")[:2]
    frame = read_locus(accession, gene, path)
    frames.append(frame)
    frame.to_csv(f"{OUT}/{accession}.{gene}.standardized.tsv.gz", sep="\t", index=False, compression="gzip")

all_frame = pd.concat(frames, ignore_index=True)
all_frame.to_csv(f"{OUT}/all_cgrp_loci.standardized.tsv.gz", sep="\t", index=False, compression="gzip")

summaries = []
for (accession, gene), frame in all_frame.groupby(["accession", "gene"], sort=True):
    lead = frame.loc[frame["p"].idxmin()]
    gene_frame = frame[frame["in_gene"]]
    gene_lead = gene_frame.loc[gene_frame["p"].idxmin()] if len(gene_frame) else None
    summaries.append(
        {
            "accession": accession,
            "cohort": ACCESSIONS[accession]["cohort"],
            "gene": gene,
            "n_variants_window": len(frame),
            "n_p_lt_5e8_window": int((frame["p"] < 5e-8).sum()),
            "n_p_lt_1e5_window": int((frame["p"] < 1e-5).sum()),
            "lead_rsid": lead["rsid"],
            "lead_pos_GRCh38": int(lead["pos"]),
            "lead_p": lead["p"],
            "lead_effect": lead["effect"],
            "lead_effect_scale": ACCESSIONS[accession]["effect"],
            "lead_distance_to_gene_bp": int(lead["distance_to_gene"]),
            "lead_in_gene": bool(lead["in_gene"]),
            "gene_body_n_variants": len(gene_frame),
            "gene_body_min_p": gene_lead["p"] if gene_lead is not None else np.nan,
            "gene_body_lead_rsid": gene_lead["rsid"] if gene_lead is not None else None,
            "gene_body_n_p_lt_5e8": int((gene_frame["p"] < 5e-8).sum()),
        }
    )
summary = pd.DataFrame(summaries)
summary.to_csv(f"{OUT}/locus_summary.tsv", sep="\t", index=False)


def align_and_meta(left, right):
    key = ["gene", "chrom", "pos", "rsid"]
    l = left[key + ["effect_allele", "other_allele", "log_or", "se", "p", "eaf"]].copy()
    r = right[key + ["effect_allele", "other_allele", "log_or", "se", "p", "eaf"]].copy()
    merged = l.merge(r, on=key, suffixes=("_mvp", "_ukb"))
    same = (merged["effect_allele_mvp"] == merged["effect_allele_ukb"]) & (
        merged["other_allele_mvp"] == merged["other_allele_ukb"]
    )
    swapped = (merged["effect_allele_mvp"] == merged["other_allele_ukb"]) & (
        merged["other_allele_mvp"] == merged["effect_allele_ukb"]
    )
    merged = merged[same | swapped].copy()
    merged["aligned"] = same.loc[merged.index]
    merged.loc[~merged["aligned"], "log_or_ukb"] *= -1
    merged.loc[~merged["aligned"], "eaf_ukb"] = 1 - merged.loc[~merged["aligned"], "eaf_ukb"]
    merged = merged.replace([np.inf, -np.inf], np.nan)
    merged = merged.dropna(subset=["log_or_mvp", "se_mvp", "log_or_ukb", "se_ukb"])
    merged = merged[(merged["se_mvp"] > 0) & (merged["se_ukb"] > 0)]
    w1 = 1 / merged["se_mvp"] ** 2
    w2 = 1 / merged["se_ukb"] ** 2
    merged["beta_meta"] = (w1 * merged["log_or_mvp"] + w2 * merged["log_or_ukb"]) / (w1 + w2)
    merged["se_meta"] = np.sqrt(1 / (w1 + w2))
    merged["z_meta"] = merged["beta_meta"] / merged["se_meta"]
    merged["p_meta"] = 2 * stats.norm.sf(np.abs(merged["z_meta"]))
    merged["q"] = w1 * (merged["log_or_mvp"] - merged["beta_meta"]) ** 2 + w2 * (
        merged["log_or_ukb"] - merged["beta_meta"]
    ) ** 2
    merged["p_het"] = stats.chi2.sf(merged["q"], 1)
    merged["i2"] = np.clip((merged["q"] - 1) / merged["q"], 0, 1)
    merged["direction_concordant"] = np.sign(merged["log_or_mvp"]) == np.sign(merged["log_or_ukb"])
    return merged


meta_frames = []
for gene in GENES:
    mvp = all_frame[(all_frame["accession"] == "GCST90475837") & (all_frame["gene"] == gene)]
    ukb = all_frame[(all_frame["accession"] == "GCST90671940") & (all_frame["gene"] == gene)]
    meta = align_and_meta(mvp, ukb)
    g = GENES[gene]
    meta["in_gene"] = meta["pos"].between(g["start"], g["end"])
    meta["distance_to_gene"] = np.where(
        meta["pos"] < g["start"], g["start"] - meta["pos"],
        np.where(meta["pos"] > g["end"], meta["pos"] - g["end"], 0)
    )
    meta_frames.append(meta)
    meta.to_csv(f"{OUT}/MVP_UKB_meta.{gene}.tsv.gz", sep="\t", index=False, compression="gzip")

meta_all = pd.concat(meta_frames, ignore_index=True)
meta_all.to_csv(f"{OUT}/MVP_UKB_meta.all.tsv.gz", sep="\t", index=False, compression="gzip")

meta_summary = []
for gene, frame in meta_all.groupby("gene"):
    lead = frame.loc[frame["p_meta"].idxmin()]
    gene_frame = frame[frame["in_gene"]]
    gene_lead = gene_frame.loc[gene_frame["p_meta"].idxmin()] if len(gene_frame) else None
    # A simple empirical check: the rank of the locus lead among all variants in
    # the 2 Mb window, and the number of variants passing fixed thresholds.
    meta_summary.append(
        {
            "gene": gene,
            "n_shared_variants_meta": len(frame),
            "n_p_meta_lt_5e8": int((frame["p_meta"] < 5e-8).sum()),
            "n_p_meta_lt_2.5e6_region_bonferroni": int((frame["p_meta"] < 0.05 / len(frame)).sum()),
            "lead_rsid": lead["rsid"],
            "lead_pos_GRCh38": int(lead["pos"]),
            "lead_p_meta": lead["p_meta"],
            "lead_beta_meta_log_or": lead["beta_meta"],
            "lead_se_meta": lead["se_meta"],
            "lead_or_meta": math.exp(lead["beta_meta"]),
            "lead_p_mvp": lead["p_mvp"],
            "lead_p_ukb": lead["p_ukb"],
            "lead_beta_mvp": lead["log_or_mvp"],
            "lead_beta_ukb": lead["log_or_ukb"],
            "lead_direction_concordant": bool(lead["direction_concordant"]),
            "lead_p_het": lead["p_het"],
            "lead_i2": lead["i2"],
            "lead_distance_to_gene_bp": int(lead["distance_to_gene"]),
            "lead_in_gene": bool(lead["in_gene"]),
            "gene_body_n_variants_meta": len(gene_frame),
            "gene_body_min_p_meta": gene_lead["p_meta"] if gene_lead is not None else np.nan,
            "gene_body_lead_rsid": gene_lead["rsid"] if gene_lead is not None else None,
            "gene_body_n_p_meta_lt_5e8": int((gene_frame["p_meta"] < 5e-8).sum()),
        }
    )
meta_summary = pd.DataFrame(meta_summary)
meta_summary.to_csv(f"{OUT}/MVP_UKB_meta_summary.tsv", sep="\t", index=False)

print("LOCUS SUMMARY")
print(summary.to_string(index=False))
print("\nMVP + UKB FIXED-EFFECT META SUMMARY")
print(meta_summary.to_string(index=False))

# Signed-effect concordance at variants selected independently in either cohort.
for gene, frame in meta_all.groupby("gene"):
    selected = frame[(frame["p_mvp"] < 1e-4) | (frame["p_ukb"] < 1e-4)]
    if len(selected):
        rho, p_rho = stats.spearmanr(selected["log_or_mvp"], selected["log_or_ukb"])
        sign = (np.sign(selected["log_or_mvp"]) == np.sign(selected["log_or_ukb"])).mean()
        print(
            f"\n{gene}: selected={len(selected)} Spearman_rho={rho:.4f} "
            f"p={p_rho:.3g} sign_concordance={sign:.4f}"
        )
    else:
        print(f"\n{gene}: no variants with p<1e-4 in either cohort")
