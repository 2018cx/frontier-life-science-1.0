#!/usr/bin/env python3
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
import requests
from scipy.stats import chi2, norm


OUT = Path("/app/analysis/finn_gen")
OUT.mkdir(parents=True, exist_ok=True)
PHENOTYPES = ["G6_MIGRAINE", "G6_MIGRAINE_NO_AURA", "MIGRAINE_TRIPTAN"]
WINDOW = 1_000_000
GENES = ["CALCA", "CALCRL", "RAMP1", "TRPM8"]


def fetch_json(url, path):
    path.write_text(requests.get(url, timeout=60).text)
    return json.loads(path.read_text())


gene_data = {}
for gene in GENES:
    url = f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{gene}?content-type=application/json"
    gene_data[gene] = fetch_json(url, OUT / f"gene_{gene}_GRCh38.json")

pheno_data = {}
for pheno in PHENOTYPES:
    url = f"https://r12.finngen.fi/api/pheno/{pheno}"
    pheno_data[pheno] = fetch_json(url, OUT / f"pheno_{pheno}.json")

summary_rows = []
all_significant = []
for pheno in PHENOTYPES:
    url = f"https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_{pheno}.gz"
    tabix = pysam.TabixFile(url)
    for gene in GENES:
        info = gene_data[gene]
        chrom = info["seq_region_name"]
        start = max(1, info["start"] - WINDOW)
        end = info["end"] + WINDOW
        rows = [line.split("\t") for line in tabix.fetch(chrom, start, end)]
        cols = ["chrom", "pos", "ref", "alt", "rsids", "nearest_genes", "pval", "mlogp", "beta", "sebeta", "af_alt", "af_alt_cases", "af_alt_controls"]
        df = pd.DataFrame(rows, columns=cols)
        for col in ["pos", "pval", "mlogp", "beta", "sebeta", "af_alt", "af_alt_cases", "af_alt_controls"]:
            df[col] = pd.to_numeric(df[col], errors="coerce")
        df.insert(0, "phenotype", pheno)
        df.insert(1, "gene_window", gene)
        raw_path = OUT / f"{pheno}__{gene}.raw.tsv"
        df.to_csv(raw_path, sep="\t", index=False)
        best = df.loc[df["pval"].idxmin()].copy()
        best["region"] = f"{chrom}:{start}-{end}"
        best["n_variants"] = len(df)
        best["n_p_lt_5e8"] = int((df["pval"] < 5e-8).sum())
        best["bonferroni_p_region"] = min(1.0, best["pval"] * len(df))
        best["wald_p"] = 2 * norm.sf(abs(best["beta"] / best["sebeta"]))
        best["p_value_abs_log10_ratio"] = abs(np.log10(best["pval"]) - np.log10(best["wald_p"]))
        best["odds_ratio"] = np.exp(best["beta"])
        best["or_ci_low"] = np.exp(best["beta"] - 1.96 * best["sebeta"])
        best["or_ci_high"] = np.exp(best["beta"] + 1.96 * best["sebeta"])
        best["source_url"] = url
        best["raw_sha256"] = hashlib.sha256(raw_path.read_bytes()).hexdigest()
        summary_rows.append(best)
        significant = df.loc[df["pval"] < 5e-8].copy()
        significant["gene_window"] = gene
        all_significant.append(significant)
        print(pheno, gene, best["rsids"], best["pos"], f"p={best['pval']:.4g}", f"beta={best['beta']:.4f}", f"OR={best['odds_ratio']:.4f}", f"n_sig={best['n_p_lt_5e8']}", flush=True)

summary = pd.DataFrame(summary_rows)
summary.to_csv(OUT / "region_summary.tsv", sep="\t", index=False)
if all_significant:
    pd.concat(all_significant, ignore_index=True).to_csv(OUT / "genomewide_significant_region_variants.tsv", sep="\t", index=False)
(OUT / "phenotype_metadata.json").write_text(json.dumps(pheno_data, indent=2))
(OUT / "gene_metadata.json").write_text(json.dumps(gene_data, indent=2))
