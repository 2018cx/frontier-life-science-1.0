#!/usr/bin/env python3
"""Plot raw association data around the overlapping CALCA/CALCB locus."""
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = "/app/analysis"
OUT = f"{ROOT}/results"
data = pd.read_csv(f"{OUT}/all_cgrp_loci.standardized.tsv.gz", sep="\t")
data = data[data["gene"] == "CALCA"].copy()

labels = {
    "GCST90671940": "UK Biobank self-reported migraine",
    "GCST90000016": "GERA + UK Biobank multi-ancestry meta-analysis",
    "GCST90475837": "Million Veteran Program European PheCode 340",
}
colors = {
    "GCST90671940": "#1f77b4",
    "GCST90000016": "#d62728",
    "GCST90475837": "#2ca02c",
}

fig, axes = plt.subplots(3, 1, figsize=(10, 8), sharex=True)
for ax, accession in zip(axes, labels):
    frame = data[data["accession"] == accession]
    x = frame["pos"] / 1e6
    y = -np.log10(frame["p"])
    ax.scatter(x, y, s=8, alpha=0.65, color=colors[accession], linewidths=0)
    ax.axhline(-np.log10(5e-8), color="black", linestyle="--", linewidth=1)
    ax.axvspan(14.966622, 14.972357, color="gold", alpha=0.35, label="CALCA")
    ax.axvspan(14.904997, 15.083701, color="purple", alpha=0.10, label="CALCB")
    lead = frame.loc[frame["p"].idxmin()]
    ax.scatter([lead["pos"] / 1e6], [-np.log10(lead["p"])], s=35, color="black", zorder=5)
    ax.annotate(
        lead["rsid"],
        (lead["pos"] / 1e6, -np.log10(lead["p"])),
        xytext=(5, 5),
        textcoords="offset points",
        fontsize=8,
    )
    ax.set_ylabel("-log10 P")
    ax.set_title(labels[accession], fontsize=10)
    ax.set_xlim(14.85, 15.15)
    ax.set_ylim(0, max(10, y.max() + 0.7))
    ax.grid(alpha=0.15)

axes[0].legend(loc="upper left", fontsize=8, frameon=False)
axes[-1].set_xlabel("Chromosome 11 position (Mb, GRCh38)")
fig.suptitle("Migraine association across the overlapping CALCA/CALCB locus", fontsize=12)
fig.tight_layout()
path = f"{OUT}/CALCA_CALCB_locus.png"
fig.savefig(path, dpi=180)
print(path)
