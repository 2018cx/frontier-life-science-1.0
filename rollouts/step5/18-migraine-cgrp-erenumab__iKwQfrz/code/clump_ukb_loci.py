#!/usr/bin/env python3
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pysam


OUT = Path("/app/analysis/ukb_gera")
panel = pd.read_csv("/app/data/1000G_phase3_samples.panel", sep="\t")
eur_samples = panel.loc[panel["super_pop"] == "EUR", "sample"].tolist()
VCF_BASE = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr{chrom}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"

all_clumps = []
all_members = []
for gene in ["CALCA", "CALCRL", "RAMP1", "TRPM8"]:
    raw = pd.read_csv(OUT / f"{gene}.raw.tsv", sep="\t")
    significant = raw.loc[raw["p_value"] < 5e-8].copy().sort_values("p_value")
    if significant.empty:
        print(gene, "no genome-wide significant variants", flush=True)
        continue
    chrom = str(significant.iloc[0]["chromosome"])
    vcf = pysam.VariantFile(VCF_BASE.format(chrom=chrom))
    samples = list(vcf.header.samples)
    sample_indices = [samples.index(sample) for sample in eur_samples]
    variant_map = {}
    for _, row in significant.iterrows():
        key = (int(row["base_pair_location"]), tuple(sorted([row["effect_allele"], row["other_allele"]])))
        variant_map.setdefault(key, []).append(row["variant_id"])
    start = int(significant["base_pair_location"].min()) - 1
    end = int(significant["base_pair_location"].max())
    dosage_by_id = {}
    for record in vcf.fetch(chrom, start, end):
        matched = variant_map.get((record.pos, tuple(sorted(record.alleles))), [])
        if not matched or len(record.alleles) != 2:
            continue
        dosage = np.full(len(eur_samples), np.nan)
        for output_index, sample_index in enumerate(sample_indices):
            genotype = record.samples[sample_index]["GT"]
            if genotype is None or any(allele is None or allele not in (0, 1) for allele in genotype):
                continue
            dosage[output_index] = sum(genotype)
        for variant_id in matched:
            dosage_by_id[variant_id] = dosage
    ids = [variant_id for variant_id in significant["variant_id"] if variant_id in dosage_by_id]
    matrix = np.full((len(ids), len(ids)), np.nan)
    for index_a, variant_a in enumerate(ids):
        for index_b, variant_b in enumerate(ids):
            mask = np.isfinite(dosage_by_id[variant_a]) & np.isfinite(dosage_by_id[variant_b])
            matrix[index_a, index_b] = np.corrcoef(dosage_by_id[variant_a][mask], dosage_by_id[variant_b][mask])[0, 1] ** 2 if mask.sum() >= 50 else np.nan
    pd.DataFrame(matrix, index=ids, columns=ids).to_csv(OUT / f"{gene}.significant_variant_ld_r2.tsv", sep="\t")
    remaining = set(range(len(ids)))
    clump_number = 0
    while remaining:
        lead_index = min(remaining, key=lambda index: significant.loc[significant["variant_id"] == ids[index], "p_value"].iloc[0])
        clump_number += 1
        members = [index for index in sorted(remaining) if index == lead_index or (np.isfinite(matrix[lead_index, index]) and matrix[lead_index, index] > 0.2)]
        for index in members:
            remaining.remove(index)
        lead = significant.loc[significant["variant_id"] == ids[lead_index]].iloc[0]
        all_clumps.append({"gene_window": gene, "clump": clump_number, "lead_variant": lead["variant_id"], "lead_position": int(lead["base_pair_location"]), "lead_p": lead["p_value"], "lead_or": lead["odds_ratio"], "n_significant_variants_with_ld": len(ids), "n_clump_members": len(members)})
        for index in members:
            member = significant.loc[significant["variant_id"] == ids[index]].iloc[0]
            all_members.append({"gene_window": gene, "clump": clump_number, "variant_id": member["variant_id"], "position": int(member["base_pair_location"]), "p": member["p_value"], "or": member["odds_ratio"], "r2_with_clump_lead": matrix[lead_index, index]})
    print(gene, "significant", len(significant), "with_1000G_LD", len(ids), "clumps", clump_number, flush=True)

pd.DataFrame(all_clumps).to_csv(OUT / "significant_locus_clumps.tsv", sep="\t", index=False)
pd.DataFrame(all_members).to_csv(OUT / "significant_locus_clump_members.tsv", sep="\t", index=False)
(OUT / "clumping_metadata.json").write_text(json.dumps({"reference": "1000 Genomes phase 3 EUR", "n_samples": len(eur_samples), "r2_threshold": 0.2, "window_bp": 1_000_000}, indent=2))
