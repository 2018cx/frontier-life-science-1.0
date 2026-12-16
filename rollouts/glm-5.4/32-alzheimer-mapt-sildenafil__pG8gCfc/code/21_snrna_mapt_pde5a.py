"""GSE138852 (Lau et al. 2020, human entorhinal cortex snRNA-seq; AD vs control).
Q1: Which cell types express MAPT? (tau pathology target cell type)
Q2: Is MAPT lower in AD nuclei within neurons (cell-level; no subject-level replication available in the file)?
Q3: Which cell types express PDE5A (sildenafil's established target) and PDE genes?
"""
import pandas as pd, numpy as np, re
from scipy import stats
cnt = pd.read_csv("/app/data/raw/GSE138852_counts.csv.gz", index_col=0)
cov = pd.read_csv("/app/data/raw/GSE138852_covariates.csv.gz", index_col=0)
cnt = cnt[cov.index]
print("genes x nuclei:", cnt.shape)
tot = cnt.sum(0)
cpm = np.log1p(cnt.divide(tot, axis=1) * 1e4)  # log1p CP10k
ct = cov["oupSample.cellType"]; cond = cov["oupSample.batchCond"]
genes = ["MAPT", "PDE5A", "PDE1B", "PDE4B", "PDE4D", "PDE2A", "PDE10A", "PDE9A", "GUCY1A2", "GUCY1B2", "PRKG1", "PRKG2",
         "SLC17A7", "GAD1", "GFAP", "MBP", "CSF1R", "RBFOX3", "SYT1", "APP", "CLDN5"]
rows = []
for c in sorted(ct.unique()):
    idx = ct == c
    for g in genes:
        if g not in cpm.index: continue
        v = cpm.loc[g, idx]
        rows.append({"celltype": c, "gene": g, "n_cells": int(idx.sum()), "frac_expressing": float((v > 0).mean()),
                     "mean_log1p_cp10k": float(v.mean())})
tab = pd.DataFrame(rows)
piv = tab.pivot(index="gene", columns="celltype", values="frac_expressing")
print("\nFraction of nuclei expressing gene, by cell type:")
print(piv.round(3).to_string())
tab.to_csv("/app/analysis/tables/snrna_GSE138852_celltype_expression.csv", index=False)

# cell-level AD vs control within neurons (Mann-Whitney on log-normalized values)
print("\nNeurons: AD vs control (cell-level test, no subject-level replication)")
out = []
for g in ["MAPT", "SLC17A7", "SYT1", "RBFOX3", "APP", "PDE5A"]:
    if g not in cpm.index: continue
    a = cpm.loc[g, (ct == "neuron") & (cond == "AD")]; b = cpm.loc[g, (ct == "neuron") & (cond == "ct")]
    u = stats.mannwhitneyu(a, b)
    out.append({"gene": g, "mean_AD": a.mean(), "mean_CT": b.mean(), "log2FC": np.log2((a.mean() + 0.1) / (b.mean() + 0.1)),
                "p": u.pvalue, "n_AD": len(a), "n_CT": len(b)})
res = pd.DataFrame(out); print(res.to_string())
res.to_csv("/app/analysis/tables/snrna_GSE138852_neuron_AD_vs_ct.csv", index=False)
