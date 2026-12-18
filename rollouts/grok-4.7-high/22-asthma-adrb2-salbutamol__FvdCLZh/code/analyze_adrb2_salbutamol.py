#!/usr/bin/env python3
"""Recompute ADRB2/asthma/salbutamol evidence from local raw files.

Inputs (downloaded separately, not regenerated here):
  /app/data/raw/gtex_median_tpm.gct.gz
  /app/data/raw/travaglini_smartseq.h5ad
  /app/data/raw/geo/GSE52778_All_Sample_FPKM_Matrix.txt.gz
  /app/data/raw/geo/GSE58434_All_Sample_FPKM_Matrix.txt.gz
  /app/data/raw/gwas/asthma_20002_1111_chr5_ADRB2_window.tsv
  /app/data/raw/gwas/asthma_20002_1111_chr10_ADRB1_window.tsv
  /app/data/raw/pdb/{7DHI,4LDO,4LDL,2Y04,2RH1}.pdb
  /app/data/raw/uniprot/ADRB{1,2}.fasta
  /app/data/raw/chem/*.json
  /app/data/raw/pdb/{68H,ALE,XQC,P0G}.sdf

The numeric claims in /app/proof/report.md were produced by the exploratory
commands in the session; this script reruns the core tables.
"""
from __future__ import annotations

import gzip
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy import stats

GENES = ["ADRB1", "ADRB2", "ADRB3", "ACTA2", "TAGLN", "CNN1", "CHRM3", "GNAS", "KCNMA1"]


def gtex_medians(path: str) -> pd.DataFrame:
    rows = []
    with gzip.open(path, "rt") as handle:
        handle.readline()
        handle.readline()
        header = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if parts[1] in {"ADRB1", "ADRB2", "ADRB3", "CHRM3", "ACTA2", "GNAS"}:
                for i, tissue in enumerate(header[2:], start=2):
                    rows.append({"gene": parts[1], "tissue": tissue, "median_tpm": float(parts[i])})
    return pd.DataFrame(rows)


def gwas_gene_summary(path: str, start: int, end: int, pos_col: str = "pos") -> dict:
    df = pd.read_csv(path, sep="\t")
    if pos_col not in df.columns:
        df[pos_col] = df["variant"].str.split(":").str[1].astype(int)
    gene = df[(df[pos_col] >= start) & (df[pos_col] <= end)].copy()
    if "minor_AF" in gene.columns:
        maf = gene["minor_AF"]
        low = gene["low_confidence_variant"].astype(str).str.lower().eq("true")
    else:
        maf = gene["maf"]
        low = gene["low"].astype(str).str.lower().eq("true")
    common = gene[(maf > 0.01) & (~low)]
    return {
        "n_gene": int(len(gene)),
        "n_common_confident": int(len(common)),
        "min_p_all": float(gene["pval"].min()) if len(gene) else np.nan,
        "min_p_common": float(common["pval"].min()) if len(common) else np.nan,
        "max_abs_t_common": float(common["tstat"].abs().max()) if "tstat" in common and len(common) else np.nan,
    }


def paired_gene(mat: pd.DataFrame, pairs: list[tuple[str, str]], gene: str) -> dict:
    base = np.array([float(mat.loc[gene, b]) for b, _ in pairs])
    alb = np.array([float(mat.loc[gene, a]) for _, a in pairs])
    tt = stats.ttest_rel(np.log2(alb + 0.25), np.log2(base + 0.25))
    return {
        "n": len(pairs),
        "mean_base": float(base.mean()),
        "mean_alb": float(alb.mean()),
        "n_decrease": int((alb < base).sum()),
        "t": float(tt.statistic),
        "p": float(tt.pvalue),
    }


if __name__ == "__main__":
    gtex = gtex_medians("/app/data/raw/gtex_median_tpm.gct.gz")
    lung = gtex[gtex.tissue == "Lung"].sort_values("median_tpm", ascending=False)
    print("GTEx lung")
    print(lung.to_string(index=False))
    adrb2 = gtex[gtex.gene == "ADRB2"].sort_values("median_tpm", ascending=False).reset_index(drop=True)
    print("ADRB2 lung rank", int(adrb2.index[adrb2.tissue == "Lung"][0]) + 1, "of", len(adrb2))
    print("ADRB2 gene window", gwas_gene_summary(
        "/app/data/raw/gwas/asthma_20002_1111_chr5_ADRB2_window.tsv", 148206156, 148208196
    ))
    print("ADRB1 gene window", gwas_gene_summary(
        "/app/data/raw/gwas/asthma_20002_1111_chr10_ADRB1_window.tsv", 115803806, 115806667
    ))
