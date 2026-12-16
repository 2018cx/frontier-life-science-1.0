#!/usr/bin/env python3
"""Tissue distribution of the gastric H+/K+-ATPase subunits from GTEx v8 median TPM.

Input : GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz
        (54 tissues, median across 17,382 samples; gene symbol in the Description column)
Output: /app/analysis/out/gtex_gene_table.tsv, gtex_tissue_specificity.tsv, gtex_stomach_vs_other.png
"""
import gzip, sys, os
import numpy as np
import pandas as pd

RAW = "/app/data/raw"
OUT = "/app/analysis/out"
os.makedirs(OUT, exist_ok=True)
fn = os.path.join(RAW, "gtex_median_tpm.gct.gz")

with gzip.open(fn, "rt") as fh:
    fh.readline()          # #1.2
    fh.readline()          # dims
    df = pd.read_csv(fh, sep="\t", dtype=str)

tissues = [c for c in df.columns if c not in ("Name", "Description")]
df = df.rename(columns={"Name": "gene_id", "Description": "symbol"})
for t in tissues:
    df[t] = pd.to_numeric(df[t], errors="coerce")
log = open(os.path.join(OUT, "gtex_log.txt"), "w")


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s); log.write(s + "\n")


say("genes rows:", len(df), "tissues:", len(tissues))

genes = ["ATP4A", "ATP4B", "ATP12A", "ATP2A1", "ATP2A2", "ATP2A3", "ATP1A1", "ATP1A2", "ATP1A3",
         "ATP6V1B2", "ATP6V0A4", "HRH1", "HRH2", "CHRM1", "CHRM3", "CCKBR", "GAST", "GASTR",
         "SST", "PGC", "GIF", "KCNQ1", "SLC26A9", "CFTR", "SLC12A2", "CA2", "CDH1", "VIM"]
genes = [g for g in genes if g in set(df.symbol)]
sub = df[df.symbol.isin(genes)].copy()
# a symbol can map to several Ensembl ids (paralogous HOGs / readthrough); keep every row
sub["stomach"] = sub["Stomach"]
sub["max_other"] = sub[[t for t in tissues if t != "Stomach"]].max(axis=1)
sub["median_all"] = sub[tissues].median(axis=1)
sub["rank_in_stomach"] = sub["stomach"].rank(ascending=False)
sub["spec_stomach_vs_max_other"] = (sub["stomach"] + 0.1) / (sub["max_other"] + 0.1)
sub["spec_stomach_vs_median"] = (sub["stomach"] + 0.1) / (sub["median_all"] + 0.1)
sub["rank_other_max_tissue"] = sub[[t for t in tissues if t != "Stomach"]].idxmax(axis=1)
cols = ["symbol", "gene_id", "stomach", "rank_in_stomach", "max_other", "rank_other_max_tissue",
        "spec_stomach_vs_max_other", "spec_stomach_vs_median", "Esophagus - Mucosa", "Esophagus - Muscularis"]
sub[cols].sort_values("stomach", ascending=False).to_csv(os.path.join(OUT, "gtex_gene_table.tsv"), sep="\t", index=False)
say(sub[cols].sort_values("stomach", ascending=False).to_string(index=False))

# Where does each gene rank among all genes *within* the stomach?
stom = df.set_index("symbol")["Stomach"].groupby(level=0).max()
stom_rank = stom.rank(ascending=False)
n_expressed = int((stom > 1).sum())
say("\nGenes with stomach median TPM > 1:", n_expressed, "of", len(stom))
for g in genes:
    say(f"{g:8s} stomach TPM={stom.get(g, np.nan):9.2f}  rank in stomach={int(stom_rank.get(g, -1)):6d}  "
        f"percentile={(1 - stom_rank.get(g, 1) / len(stom)) * 100:6.2f}")

# Genome-wide context: how many genes are at least as stomach-specific as ATP4A/ATP4B?
df["max_other"] = df[[t for t in tissues if t != "Stomach"]].max(axis=1)
spec = (df["Stomach"] + 0.1) / (df["max_other"] + 0.1)
for g in ["ATP4A", "ATP4B"]:
    v = float(df.loc[df.symbol == g, "Stomach"].max())
    s_g = float(((df["Stomach"] + 0.1) / (df["max_other"] + 0.1))[df.symbol == g].max())
    say(f"{g}: stomach TPM {v:.1f}; genes with stomach TPM>=ATP4A/ATP4B and specificity>=: "
        f"{int(((df['Stomach'] >= v) & (spec >= s_g)).sum())}")
say("\nTop 15 stomach-specific genes (stomach TPM>50):")
top = (df.assign(spec=spec)[df["Stomach"] > 50].sort_values("spec", ascending=False)
      .loc[:, ["symbol", "Stomach", "max_other", "spec"]].head(15))
say(top.to_string(index=False))

# Tissue profile of the two subunits + comparators for the figure
prof = df[df.symbol.isin(["ATP4A", "ATP4B", "ATP12A", "HRH2", "CHRM3", "CCKBR"])].groupby("symbol")[tissues].max()
prof.to_csv(os.path.join(OUT, "gtex_profiles.tsv"), sep="\t")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
order = prof.loc["ATP4A"].sort_values(ascending=False).index
fig, axes = plt.subplots(2, 1, figsize=(11, 7), sharex=True)
x = np.arange(len(order))
for i, g in enumerate(["ATP4A", "ATP4B"]):
    ax = axes[i]
    ax.bar(x, np.log10(prof.loc[g, order] + 0.1), color=["#c0392b" if t == "Stomach" else "#95a5a6" for t in order])
    ax.set_ylabel(f"{g}\nlog10(TPM+0.1)")
    ax.set_title(f"GTEx v8 median TPM — {g} (stomach in red)", fontsize=10)
axes[1].set_xticks(x); axes[1].set_xticklabels(order, rotation=90, fontsize=7)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "gtex_stomach_specificity.png"), dpi=150)
say("\nwrote", os.path.join(OUT, "gtex_stomach_specificity.png"))
log.close()
