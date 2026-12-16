"""Create compact, reproducible tables and figure for the report."""
from pathlib import Path
import json
import hashlib
import platform
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import Bio
import rdkit
import pydeseq2

ROOT = Path("/app/analysis")
af = json.loads((ROOT / "JAK_pocket_pose_transfer.json").read_text())["proteins"]
exp = json.loads((ROOT / "JAK_experimental_pocket_pose_transfer.json").read_text())["proteins"]
identity = json.loads((ROOT / "chemical_identity.json").read_text())
disease = json.loads((ROOT / "GSE315250_summary.json").read_text())
sig = pd.read_csv(ROOT / "GSE315250_interferon_signature_DESeq2.csv", index_col=0)

rows = []
for name, source in [("AlphaFold", af), ("Experimental pockets", exp)]:
    for protein, values in source.items():
        rows.append({
            "coordinate_set": name,
            "protein": protein,
            "severe_clashes_lt_2.5A": values["heavy_atom_pairs_below_2.5_A"],
            "close_contacts_lt_4A": values["heavy_atom_pairs_below_4.0_A"],
            "minimum_distance_A": values["minimum_heavy_atom_distance_A"],
            "interpretation": "rigid pose-transfer prediction; not affinity",
        })
pd.DataFrame(rows).to_csv(ROOT / "pocket_compatibility_summary.csv", index=False)

fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), gridspec_kw={"width_ratios": [1, 1.35]})
ax = axes[0]
labels = ["TYK2\ncontrol", "JAK1", "JAK2", "JAK3"]
af_values = [af[k]["heavy_atom_pairs_below_2.5_A"] for k in ["TYK2_AF", "JAK1", "JAK2", "JAK3"]]
exp_values = [exp["TYK2_control"]["heavy_atom_pairs_below_2.5_A"],
              exp["JAK1_apo"]["heavy_atom_pairs_below_2.5_A"],
              exp["JAK2_apo"]["heavy_atom_pairs_below_2.5_A"], np.nan]
x = np.arange(4)
ax.bar(x - .18, af_values, .36, label="AlphaFold coordinates")
ax.bar(x + .18, exp_values, .36, label="Experimental pockets")
ax.set_xticks(x, labels)
ax.set_ylabel("Ligand–protein heavy-atom pairs < 2.5 Å")
ax.set_title("Structural compatibility: prediction only")
ax.legend(frameon=False, fontsize=8)
ax.text(3, max(af_values) * .55, "JAK3: no experimental\npocket structure used", ha="center", fontsize=8)

ax = axes[1]
plot_genes = [
    "Ifitm3", "Irf7", "Oas3", "Bst2", "Isg15", "Stat2", "Oas1a",
    "Ifit1", "Tyk2", "Stat1", "Ifnar1", "Ifnar2", "Ifih1", "Mx1",
]
plot_genes = [g for g in plot_genes if g in sig.index]
vals = sig.loc[plot_genes, "log2FoldChange"]
colors = ["#b23b3b" if v > 0 else "#3468a8" for v in vals]
ax.barh(np.arange(len(vals)), vals, color=colors)
ax.set_yticks(np.arange(len(vals)), plot_genes)
ax.invert_yaxis()
ax.axvline(0, color="black", lw=.8)
ax.set_xlabel("DESeq2 log2 fold change (TDP43-NLS / GFP)")
ax.set_title("Auxiliary mouse BV2 perturbation; not human AD")
ax.text(.99, .02, "31 signature genes detected\n17 up / 5 down at FDR < 0.05",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=8)
fig.tight_layout()
fig.savefig(ROOT / "evidence_summary.png", dpi=180)
plt.close(fig)

files = [
    "6NZP.pdb", "6NZP.ccp4", "LB7.cif", "deucravacitinib_pubchem.sdf",
    "GSE315250_total_count.txt.gz", "GSE315250_fpkm.anno.txt.gz",
]
manifest = {
    "python": platform.python_version(),
    "Biopython": Bio.__version__,
    "RDKit": rdkit.__version__,
    "pydeseq2": pydeseq2.__version__,
    "input_sha256": {
        name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
        for name in files if (ROOT / name).exists()
    },
    "disease_summary": disease,
    "chemical_identity": identity,
}
(ROOT / "methods_manifest.json").write_text(json.dumps(manifest, indent=2))
print(json.dumps(manifest, indent=2)[:8000])
