"""Figures: (1) TTR variant/residue map, (2) fibril perturbation log2FC concordance."""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

T, F = "/app/analysis/tables", "/app/analysis/figures"
COL = {"core": "#b2182b", "dimer_dimer_interface": "#ef8a62", "dimer_interface": "#2166ac", "surface": "#999999"}

fig, ax = plt.subplots(2, 1, figsize=(12, 6.2), sharex=True)
bur = pd.read_csv([f"{T}/{f}" for f in os.listdir(T) if f.startswith("tetramer_residue_burial_")][0])
for c in COL:
    s = bur[bur["class"] == c]
    ax[0].scatter(s.resid, s.rel_sasa_monomer, color=COL[c], s=28, label=c)
ax[0].set_ylabel("relative SASA in monomer")
ax[0].set_title("Wild-type TTR tetramer (PDB 1ICT chains A-D): residue classes from solvent burial")
ax[0].legend(fontsize=8, ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.12))
ax[0].set_ylim(-0.02, 1.0)
v = pd.read_csv(f"{T}/variant_structure_map.csv")
v = v[v.disease]
j = np.random.default_rng(0)
for i, (_, r) in enumerate(v.iterrows()):
    ax[1].scatter(r.mature_pos, 0 + ((i % 5) - 2) * 0.12, marker="|", s=120,
                  color=COL.get(r["class"], "k"), linewidths=2 if r.label in ("V30M", "V122I", "L55P") else 1)
for lab in ("V30M", "V122I", "L55P"):
    r = v[v.label == lab]
    if len(r):
        ax[1].annotate(lab, (r.mature_pos.iloc[0], 0.45), ha="center", fontsize=9, weight="bold")
ax[1].set_yticks([])
ax[1].set_xlabel("TTR residue (mature numbering, 1-127)")
ax[1].set_title("Disease-annotated TTR variants (UniProt P02766), coloured by residue class")
ax[1].set_xlim(0, 128)
plt.tight_layout()
plt.savefig(f"{F}/fig1_TTR_variant_map.png", dpi=130)

fig, axs = plt.subplots(1, 3, figsize=(12, 4))
for ax, cell in zip(axs, ("CM", "EC", "FB")):
    a = pd.read_csv(f"{T}/GSE294021_pairedDE_{cell}_WT_vs_neg.csv").set_index("gene")
    b = pd.read_csv(f"{T}/GSE294021_pairedDE_{cell}_V122I_vs_neg.csv").set_index("gene")
    m = a.join(b, lsuffix="_wt", rsuffix="_v122i")
    m = m[m.expressed_wt]
    ax.scatter(m.log2FC_wt, m.log2FC_v122i, s=5, alpha=0.3, color="k")
    ax.axhline(0, color="grey", lw=0.5); ax.axvline(0, color="grey", lw=0.5)
    r = np.corrcoef(m.log2FC_wt, m.log2FC_v122i)[0, 1]
    ax.set_title(f"{cell}: r = {r:.2f}")
    ax.set_xlabel("log2FC, WT fibrils vs control")
axs[0].set_ylabel("log2FC, V122I fibrils vs control")
plt.suptitle("GSE294021: transcriptional response to WT and V122I TTR fibrils (passage-paired)")
plt.tight_layout()
plt.savefig(f"{F}/fig2_GSE294021_concordance.png", dpi=130)
print("figures written")
