"""Single-cell RNA-seq of human carotid atherosclerotic plaques (GSE159677):
ACLY and SLC27A2 (ACSVL1) expression by marker-defined cell type."""
import gzip

import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp

D = "/app/analysis/data/outs/filtered_feature_bc_matrix"
mat = sio.mmread(gzip.open(D + "/matrix.mtx.gz", "rb")).tocsc()   # genes x cells
feat = pd.read_csv(D + "/features.tsv.gz", sep="\t", header=None, names=["id", "sym", "type"])
bc = pd.read_csv(D + "/barcodes.tsv.gz", sep="\t", header=None)[0].values
print("matrix:", mat.shape, "genes x cells")
mat = mat.tocsr()
lib = np.asarray(mat.sum(0)).ravel()
keep = lib >= 500
mat = mat[:, keep]
bc = bc[keep]
lib = lib[keep]
print("cells with >=500 UMIs:", mat.shape[1], "median UMI", np.median(lib))

sym2i = {}
for i, s in enumerate(feat.sym):
    sym2i.setdefault(s, i)

MARK = {
    "macrophage": ["CD68", "C1QA", "C1QB", "LYVE1", "MRC1", "FCGR3A", "AIF1"],
    "T_cell": ["CD3D", "CD3E", "IL7R", "CD8A", "GZMA"],
    "B_cell": ["MS4A1", "CD79A", "CD79B", "IGHM"],
    "SMC": ["ACTA2", "MYH11", "TAGLN", "CNN1", "MYL9"],
    "endothelial": ["PECAM1", "VWF", "CDH5", "KDR", "CLDN5"],
    "fibroblast": ["DCN", "COL1A2", "LUM", "PDGFRA"],
    "mast": ["TPSAB1", "CPA3", "KIT"],
    "NK": ["NKG7", "GNLY", "KLRD1"],
}
scores = {}
for ct, genes in MARK.items():
    idx = [sym2i[g] for g in genes if g in sym2i]
    if not idx:
        continue
    sub = mat[idx, :]
    norm = sp.diags(1.0 / lib) @ sub.T  # cells x genes (UMI fraction)
    scores[ct] = np.asarray(norm.mean(1)).ravel()
S = pd.DataFrame(scores)
S["type"] = S.idxmax(1)
S["max_score"] = S.drop(columns=["type"]).max(1)
S.loc[S.max_score < 2e-4, "type"] = "unassigned"
print("\ncell type counts:")
print(S.type.value_counts().to_string())

GENES = ["ACLY", "SLC27A2", "SLC27A1", "SLC27A3", "SLC27A4", "SLC27A5", "HMGCR", "LDLR",
         "PCSK9", "SREBF2", "ACACA", "FASN", "ACSS2", "CD68", "ACTA2"]
rows = []
for g in GENES:
    if g not in sym2i:
        continue
    i = sym2i[g]
    x = np.asarray(mat[i, :].todense()).ravel()
    frac = x / lib
    for ct in sorted(S.type.unique()):
        m = (S.type == ct).values
        rows.append({"gene": g, "cell_type": ct, "n_cells": int(m.sum()),
                     "mean_UMI_frac": float(frac[m].mean() * 1e4),
                     "pct_expressing": float((x[m] > 0).mean() * 100)})
df = pd.DataFrame(rows)
df.to_csv("/app/analysis/out/plaque_scrna_expression.tsv", sep="\t", index=False)
piv = df.pivot(index="gene", columns="cell_type", values="pct_expressing")
print("\npercent of cells expressing (by marker-defined type):")
print(piv.round(1).to_string())
piv2 = df.pivot(index="gene", columns="cell_type", values="mean_UMI_frac")
print("\nmean UMI fraction x 1e4:")
print(piv2.round(2).to_string())
