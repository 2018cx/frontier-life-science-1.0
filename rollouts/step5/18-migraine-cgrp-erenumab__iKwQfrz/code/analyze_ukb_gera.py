#!/usr/bin/env python3
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2, norm


OUT = Path("/app/analysis/ukb_gera")
OUT.mkdir(parents=True, exist_ok=True)
SOURCE = Path("/app/data/gwas_GCST90000016_GRCh37.tsv")
WINDOW = 1_000_000
GENES = ["CALCA", "CALCRL", "RAMP1", "TRPM8"]
gene_data = {gene: json.loads((OUT / f"gene_{gene}_GRCh37.json").read_text()) for gene in GENES}
regions = {}
for gene, info in gene_data.items():
    regions[gene] = (info["seq_region_name"], max(1, info["start"] - WINDOW), info["end"] + WINDOW)

region_frames = {gene: [] for gene in GENES}
total = 0
missing_p = 0
invalid_p = 0
missing_or = 0
invalid_or = 0
chrom_counts = {}
significant_rows = []
pvalues_for_gc = []

for chunk in pd.read_csv(SOURCE, sep="\t", chunksize=400_000):
    total += len(chunk)
    missing_p += int(chunk["p_value"].isna().sum())
    invalid_p += int(((chunk["p_value"] < 0) | (chunk["p_value"] > 1)).sum())
    missing_or += int(chunk["odds_ratio"].isna().sum())
    invalid_or += int((chunk["odds_ratio"] <= 0).sum())
    for chrom, count in chunk["chromosome"].value_counts().items():
        chrom_counts[str(chrom)] = chrom_counts.get(str(chrom), 0) + int(count)
    valid_p = chunk["p_value"].dropna()
    pvalues_for_gc.append(valid_p.to_numpy())
    sig = chunk.loc[chunk["p_value"] < 5e-8]
    if len(sig):
        significant_rows.append(sig)
    for gene, (chrom, start, end) in regions.items():
        mask = (chunk["chromosome"].astype(str) == chrom) & (chunk["base_pair_location"].between(start, end))
        selected = chunk.loc[mask].copy()
        if len(selected):
            selected.insert(0, "gene_window", gene)
            selected["region"] = f"{chrom}:{start}-{end}"
            region_frames[gene].append(selected)

pvalues = np.concatenate(pvalues_for_gc)
lambda_gc = float(np.median(chi2.isf(pvalues, 1)) / chi2.ppf(0.5, 1))
summary_rows = []
region_outputs = []
for gene in GENES:
    df = pd.concat(region_frames[gene], ignore_index=True)
    raw_path = OUT / f"{gene}.raw.tsv"
    df.to_csv(raw_path, sep="\t", index=False)
    best = df.loc[df["p_value"].idxmin()].copy()
    best["n_variants"] = len(df)
    best["n_p_lt_5e8"] = int((df["p_value"] < 5e-8).sum())
    best["bonferroni_p_region"] = min(1.0, best["p_value"] * len(df))
    best["log_odds_ratio"] = np.log(best["odds_ratio"])
    z_from_p = norm.isf(best["p_value"] / 2)
    best["derived_se_log_or"] = abs(best["log_odds_ratio"]) / z_from_p
    best["raw_sha256"] = hashlib.sha256(raw_path.read_bytes()).hexdigest()
    summary_rows.append(best)
    region_outputs.append(df)
    print(gene, best["variant_id"], best["base_pair_location"], best["effect_allele"], best["other_allele"], f"p={best['p_value']:.4g}", f"OR={best['odds_ratio']:.4f}", f"n_sig={best['n_p_lt_5e8']}", flush=True)

summary = pd.DataFrame(summary_rows)
summary.to_csv(OUT / "region_summary.tsv", sep="\t", index=False)
all_regions = pd.concat(region_outputs, ignore_index=True)
all_regions.to_csv(OUT / "all_gene_windows.raw.tsv", sep="\t", index=False)

significant = pd.concat(significant_rows, ignore_index=True).sort_values("p_value")
significant["distance_clump_bp"] = significant.groupby("chromosome")["base_pair_location"].diff().fillna(10**12)
significant.to_csv(OUT / "genomewide_significant_variants.tsv", sep="\t", index=False)
clumps = []
for chrom, group in significant.groupby("chromosome"):
    current = []
    for _, row in group.iterrows():
        if current and row["base_pair_location"] - current[-1]["base_pair_location"] > 250_000:
            clumps.append(pd.DataFrame(current))
            current = []
        current.append(row)
    if current:
        clumps.append(pd.DataFrame(current))
clump_rows = []
for index, clump in enumerate(clumps, 1):
    lead = clump.iloc[0]
    clump_rows.append({
        "clump": index,
        "chromosome": lead["chromosome"],
        "start": int(clump["base_pair_location"].min()),
        "end": int(clump["base_pair_location"].max()),
        "n_significant_variants": len(clump),
        "lead_variant": lead["variant_id"],
        "lead_position": int(lead["base_pair_location"]),
        "lead_p": lead["p_value"],
        "lead_or": lead["odds_ratio"],
    })
pd.DataFrame(clump_rows).to_csv(OUT / "distance_clumps_250kb.tsv", sep="\t", index=False)

qc = {
    "source": str(SOURCE),
    "source_sha256": hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
    "n_variants": total,
    "missing_p": missing_p,
    "invalid_p": invalid_p,
    "missing_odds_ratio": missing_or,
    "invalid_odds_ratio": invalid_or,
    "lambda_gc_all_variants": lambda_gc,
    "n_genomewide_significant_variants": len(significant),
    "n_distance_clumps_250kb": len(clump_rows),
    "chromosome_counts": chrom_counts,
}
(OUT / "genomewide_qc.json").write_text(json.dumps(qc, indent=2, sort_keys=True))
print(json.dumps(qc, indent=2), flush=True)
