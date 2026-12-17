#!/usr/bin/env python3
"""Analyze GEO GSE104782 near-raw UMI counts with the supplied cell labels."""
from pathlib import Path
import gzip
import json

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, mannwhitneyu

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)

count_file = DATA / "GSE104782_allcells_UMI_count.txt.gz"
label_file = DATA / "GSE104782_Table_Cell_quality_information_and_clustering_information.xlsx"

with gzip.open(count_file, "rt") as handle:
    header = handle.readline().rstrip("\n").split("\t")
counts = pd.read_csv(count_file, sep="\t", index_col=0, compression="gzip",
                     dtype={name: np.int32 for name in header[1:]})
meta = pd.read_excel(label_file)
assert counts.index.is_unique and counts.columns.is_unique
meta = meta.set_index("Cell")
cells = counts.columns.intersection(meta.index)
assert len(cells) == len(counts.columns) == len(meta)
counts = counts.loc[:, cells]
meta = meta.loc[cells].copy()
meta["donor"] = meta.index.str.extract(r"^(OA\d+)_")[0].to_numpy()
meta["zone"] = meta.index.str.extract(r"_(S\d+)\.")[0].to_numpy()

lib = counts.sum(axis=0).astype(float)
norm = counts.div(lib, axis=1).mul(1e4)
lognorm = np.log1p(norm)

catabolic = ["MMP1", "MMP3", "MMP13", "ADAMTS4", "ADAMTS5"]
cartilage = ["ACAN", "COL2A1", "COMP", "COL9A1", "COL11A1", "SOX9"]
present_cat = [g for g in catabolic if g in lognorm.index]
present_cart = [g for g in cartilage if g in lognorm.index]
assert "CTSS" in lognorm.index

meta["CTSS_logCP10K"] = lognorm.loc["CTSS"].values
meta["CTSS_detected"] = (counts.loc["CTSS"].values > 0).astype(int)
meta["catabolic_score"] = lognorm.loc[present_cat].mean(axis=0).values
meta["cartilage_score"] = lognorm.loc[present_cart].mean(axis=0).values

# Independent check that supplied cluster labels correspond to recognizable
# cartilage/catabolic marker patterns; the cluster labels are not reinterpreted
# from the target gene itself.
marker_genes = ["COL2A1", "ACAN", "SOX9", "MMP3", "MMP13", "ADAMTS4",
                "ADAMTS5", "COL10A1", "RUNX2"]
marker_genes = [g for g in marker_genes if g in lognorm.index]
cluster = meta.groupby("Cluster", observed=True).agg(
    n=("CTSS_logCP10K", "size"),
    donors=("donor", "nunique"),
    CTSS_detect_pct=("CTSS_detected", lambda x: 100 * x.mean()),
    CTSS_mean_logCP10K=("CTSS_logCP10K", "mean"),
    CTSS_median_logCP10K=("CTSS_logCP10K", "median"),
    catabolic_mean=("catabolic_score", "mean"),
    cartilage_mean=("cartilage_score", "mean"),
)
for gene in marker_genes:
    cluster[f"{gene}_mean_logCP10K"] = lognorm.loc[gene].groupby(meta["Cluster"], observed=True).mean()
cluster.to_csv(OUT / "gse104782_cluster_summary.csv", float_format="%.5f")

# Correlation within donor after removing each donor's mean. This controls
# donor-level shifts and avoids treating 1,600 cells as independent donors.
ctss_resid = meta["CTSS_logCP10K"] - meta.groupby("donor")["CTSS_logCP10K"].transform("mean")
cat_resid = meta["catabolic_score"] - meta.groupby("donor")["catabolic_score"].transform("mean")
corr = spearmanr(ctss_resid, cat_resid)

# Per-donor, within-label summaries: patient is the replication unit.
donor_cluster = meta.groupby(["donor", "Cluster"], observed=True).agg(
    n=("CTSS_logCP10K", "size"),
    CTSS_detect_pct=("CTSS_detected", lambda x: 100 * x.mean()),
    CTSS_mean=("CTSS_logCP10K", "mean"),
    catabolic_mean=("catabolic_score", "mean"),
    cartilage_mean=("cartilage_score", "mean"),
).reset_index()
donor_cluster.to_csv(OUT / "gse104782_donor_cluster.csv", index=False, float_format="%.5f")

# Compare the two largest CTSS-high / catabolic-high states against the two
# highest cartilage-matrix states descriptively, with donor-paired summaries.
state_corr = cluster[["CTSS_mean_logCP10K", "catabolic_mean", "cartilage_mean"]].corr(method="spearman")

summary = {
    "n_cells": int(counts.shape[1]),
    "n_genes": int(counts.shape[0]),
    "n_donors": int(meta["donor"].nunique()),
    "clusters": {str(k): int(v) for k, v in meta["Cluster"].value_counts(dropna=False).items()},
    "library_size_median": float(lib.median()),
    "genes_catabolic_signature": present_cat,
    "genes_cartilage_signature": present_cart,
    "ctss_detected_pct_all_cells": float(100 * meta["CTSS_detected"].mean()),
    "within_donor_residual_spearman_CTSS_vs_catabolic": {
        "rho": float(corr.statistic), "p_naive_cell_level": float(corr.pvalue),
        "warning": "cell-level p value is descriptive and is not used as biological replicate evidence"
    },
    "cluster_level_spearman_CTSS_vs_catabolic": float(state_corr.loc["CTSS_mean_logCP10K", "catabolic_mean"]),
    "cluster_summary": cluster.reset_index().to_dict(orient="records"),
    "markers_used_for_validation": marker_genes,
}
(OUT / "gse104782_summary.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
