"""Figures generated only from the analysis tables."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

ROOT = Path("/app")
TAB = ROOT / "analysis/tables"
OUT = ROOT / "analysis/figures"
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({
    "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 150, "savefig.dpi": 300,
})
fig, axes = plt.subplots(1, 3, figsize=(14, 4.2), constrained_layout=True)

# A: Polar-contact distances from deposited coordinates.
contacts = pd.read_csv(TAB / "ibp_contacts_all.csv")
selected = contacts[contacts.residue.isin(["ARG", "TYR"])].copy()
selected["copy"] = selected.entry + " " + selected.ligand_chain
order = ["1EQG K", "1EQG S", "4PH9 F", "4PH9 T", "4RS0 F"]
ax = axes[0]
x = np.arange(len(order))
for offset, residue, color in [(-0.18, "TYR", "#2878B5"), (0.18, "ARG", "#E68A2E")]:
    vals = []
    for copy in order:
        entry, chain = copy.split()
        value = selected[
            (selected.entry == entry) & (selected.ligand_chain == chain)
            & (selected.residue == residue)
        ].min_heavy_atom_distance_A.min()
        vals.append(value)
    ax.bar(x + offset, vals, width=0.34, color=color, label=residue)
    for xx, value in zip(x + offset, vals):
        ax.text(xx, value + 0.05, f"{value:.2f}", ha="center", va="bottom", fontsize=7)
ax.axhline(3.5, color="gray", ls="--", lw=1, label="3.5 Å contact cutoff")
ax.set_xticks(x, order, rotation=30, ha="right")
ax.set_ylabel("Minimum heavy-atom distance (Å)")
ax.set_ylim(0, 4)
ax.set_title("A  Ibuprofen in COX active sites")
ax.legend(frameon=False, fontsize=8, loc="upper left")

# B: Hypothalamic Ptgs2 response with all replicate values.
hyp = pd.read_csv(TAB / "GSE367_selected_genes.csv").set_index("gene")
row = hyp.loc["Ptgs2"]
ax = axes[1]
colors = {"saline": "#4D4D4D", "LPS": "#C43C39", "restraint": "#3A9B7A"}
for hour in [1, 3]:
    for j, treatment in enumerate(["saline", "LPS", "restraint"]):
        xx = (hour - 1) * 4 + j
        values = np.array([
            float(v) for v in row[f"{treatment}_{hour}h_values"].split(",")
        ])
        ax.bar(xx, values.mean(), width=0.75, color=colors[treatment], alpha=0.65)
        ax.scatter(np.full(len(values), xx), values, color="black", s=20, zorder=3)
        ax.text(xx, values.mean() + 4, f"{values.mean():.1f}", ha="center", fontsize=7)
ax.set_xticks([0, 1, 2, 4, 5, 6], [
    "Saline", "LPS", "Restraint", "Saline", "LPS", "Restraint"])
ax.tick_params(axis="x", rotation=20)
ax.set_ylabel("GEO average-difference signal")
ax.set_title("B  Hypothalamic Ptgs2 after LPS")
ax.text(0, -0.19, "1 hour", transform=ax.transAxes, ha="center", fontsize=10)
ax.text(0.75, -0.19, "3 hours", transform=ax.transAxes, ha="center", fontsize=10)

# C: Prespecified sodium-channel set in the direct PGE2 experiment.
pge = pd.read_csv(TAB / "GSE268606_all_tested_genes.csv").set_index("Gene")
scn = pge[pge.index.str.match(r"^Scn[0-9]")].copy()
scn = scn[np.isfinite(scn.PGE2_vs_untreated_log2FC)]
scn = scn.sort_values("PGE2_vs_untreated_log2FC")
ax = axes[2]
ax.barh(scn.index, scn.PGE2_vs_untreated_log2FC,
        color="#6C70B5" if scn.PGE2_vs_untreated_log2FC.mean() > 0 else "#B56C70")
ax.axvline(0, color="black", lw=0.8)
summary = json.loads((TAB / "GSE268606_summary.json").read_text())
ax.axvline(summary["PGE2_Scn_mean_log2FC"], color="#C43C39", ls="--", lw=1,
           label=f"Set mean = {summary['PGE2_Scn_mean_log2FC']:.2f}")
ax.set_xlabel("PGE2 vs untreated log2 fold change")
ax.set_ylabel("Sodium-channel gene")
ax.set_title("C  Direct PGE2 treatment of DRG neurons")
ax.set_title(f"C  Direct PGE2 treatment of DRG neurons\n"
             f"Set permutation p = {summary['Scn_label_permutation_p']:.3f}; "
             f"Bonferroni p = {summary['Scn_permutation_p_Bonferroni2']:.3f}")
ax.legend(frameon=False, fontsize=8, loc="lower right")

fig.savefig(OUT / "evidence_summary.png", bbox_inches="tight")
fig.savefig(OUT / "evidence_summary.pdf", bbox_inches="tight")
print(OUT / "evidence_summary.png")
