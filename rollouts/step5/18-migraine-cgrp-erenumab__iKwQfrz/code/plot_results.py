#!/usr/bin/env python3
from pathlib import Path

import json
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


OUT = Path("/app/analysis/figures")
OUT.mkdir(parents=True, exist_ok=True)
genes = ["CALCA", "CALCRL", "RAMP1", "TRPM8"]
fig, axes = plt.subplots(len(genes), 2, figsize=(13, 15), sharex="col")
for row, gene in enumerate(genes):
    ukb = pd.read_csv(f"/app/analysis/ukb_gera/{gene}.raw.tsv", sep="\t")
    fg = pd.read_csv("/app/analysis/finn_gen/MIGRAINE_TRIPTAN__" + gene + ".raw.tsv", sep="\t")
    gene37 = json.loads(Path(f"/app/analysis/ukb_gera/gene_{gene}_GRCh37.json").read_text())
    gene38 = json.loads(Path(f"/app/analysis/finn_gen/gene_{gene}_GRCh38.json").read_text())
    for col, frame, pcol, gene_info, title in [
        (0, ukb, "p_value", gene37, "UKB/GERA (GRCh37)"),
        (1, fg, "pval", gene38, "FinnGen MIGRAINE_TRIPTAN (GRCh38)"),
    ]:
        axis = axes[row, col]
        mlogp = -np.log10(frame[pcol].clip(lower=1e-300))
        axis.scatter(frame["base_pair_location"] if col == 0 else frame["pos"], mlogp, s=7, alpha=0.55, color="#3366aa")
        axis.axhline(-np.log10(5e-8), color="#bb3333", linestyle="--", linewidth=1, label="5e-8")
        axis.axvspan(gene_info["start"], gene_info["end"], color="#44aa66", alpha=0.18, label=gene)
        axis.set_ylim(0, max(10, float(mlogp.max()) + 1))
        axis.set_title(f"{gene} — {title}")
        axis.set_ylabel("-log10(p)")
        if row == len(genes) - 1:
            axis.set_xlabel("Genomic position")
        axis.legend(loc="upper right", fontsize=8)
fig.tight_layout()
fig.savefig(OUT / "gwas_locus_scans.png", dpi=180)
plt.close(fig)

summary = json.loads(Path("/app/analysis/structures/structure_analysis_summary.json").read_text())
fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
copies = [item["copy"] for item in summary["copies"]]
calcrl = [item["buried_surface_area_antibody_calcrl_A2"] for item in summary["copies"]]
ramp1 = [item["buried_surface_area_antibody_ramp1_A2"] for item in summary["copies"]]
axes[0].bar(copies, calcrl, label="CALCRL", color="#3366aa")
axes[0].bar(copies, ramp1, bottom=calcrl, label="RAMP1", color="#66aa66")
axes[0].set_ylabel("Computed buried surface area (Å²)")
axes[0].set_title("6UMG erenumab Fab–receptor interface")
axes[0].legend()
steric = summary["antibody_cgrp_steric_overlap"]
x = list(range(len(copies)))
axes[1].bar([value - 0.18 for value in x], [item["antibody_atoms_with_cgrp_atom_lt_2_5A"] for item in steric], width=0.36, label="<2.5 Å", color="#bb3333")
axes[1].bar([value + 0.18 for value in x], [item["antibody_atoms_with_cgrp_atom_lt_4A"] for item in steric], width=0.36, label="<4 Å", color="#dd8844")
axes[1].set_xticks(x, copies)
axes[1].set_ylabel("Antibody atoms clashing with CGRP")
axes[1].set_title("Rigid-body superposition onto 7KNU")
axes[1].legend()
fig.tight_layout()
fig.savefig(OUT / "structure_metrics.png", dpi=180)
plt.close(fig)
