"""Link 1/2 tissue expression at cell resolution: GSE131778 (Wirka et al., human coronary artery scRNA-seq, 10x,
raw gene x cell UMI counts for 3 donor samples: atherosclerotic coronary, non-atherosclerotic coronary, aorta).
Processing: cells with >=200 genes, genes in >=3 cells; normalise to 1e4 counts/cell, log1p; HVG; PCA (30);
Leiden clustering; cluster annotation by marker score (macrophage CD68/CD14/LYZ, SMC ACTA2/MYH11, EC PECAM1/VWF,
T/NK CD3E/CD2, B CD79A/MS4A1, adipocytes PLIN1/ADIPOQ, mast TPSAB1/CPA3).  Output: fraction of cells expressing
and mean log-expression of ACLY, SLC27A3 (ACSVL3), SLC27A2, HMGCR, LDLR per cluster."""
import gzip, numpy as np, pandas as pd, json, sys
import scanpy as sc
f = "/app/data/raw/GSE131778_counts.txt.gz"
import scipy.sparse as sp
chunks = []; var_names = []; obs_names = None
for ch in pd.read_csv(f, sep="\t", index_col=0, chunksize=1500):
    obs_names = ch.columns; var_names += list(ch.index)
    chunks.append(sp.csr_matrix(ch.values.T.astype(np.float32)))
X = sp.hstack(chunks).tocsr(); del chunks
import anndata as ad
a = ad.AnnData(X=X, obs=pd.DataFrame(index=obs_names), var=pd.DataFrame(index=var_names))
a.var_names_make_unique(); a.obs["sample"] = [s.split("-")[-1] if "-" in s else "s" for s in obs_names]
print("loaded", a.shape, "samples:", a.obs["sample"].value_counts().to_dict())
sc.pp.filter_cells(a, min_genes=200); sc.pp.filter_genes(a, min_cells=3)
a.obs["n_umi"] = X.sum(1)[:0] if False else np.asarray(a.X.sum(1)).ravel()
sc.pp.normalize_per_cell(a, counts_per_cell_after=1e4); sc.pp.log1p(a)
a.raw = a
sc.pp.highly_variable_genes(a, n_top_genes=2000); b = a[:, a.var.highly_variable].copy()
sc.pp.scale(b, max_value=10); sc.tl.pca(b, n_comps=30, svd_solver="arpack")
sc.pp.neighbors(b, n_neighbors=15, n_pcs=30); sc.tl.leiden(b, resolution=0.6, key_added="leiden", flavor="igraph", n_iterations=2, directed=False)
a.obs["leiden"] = b.obs["leiden"].values
markers = {"Macrophage": ["CD68", "CD14", "LYZ"], "SMC": ["ACTA2", "MYH11", "TAGLN"], "EC": ["PECAM1", "VWF", "CDH5"], "T/NK": ["CD3E", "CD2", "NKG7"], "B/plasma": ["CD79A", "MS4A1", "MZB1"], "Fibro": ["LUM", "DCN", "COL1A1"], "Adipocyte": ["PLIN1", "ADIPOQ"], "Mast": ["TPSAB1", "CPA3"]}
sc.tl.score_genes(a, ["CD68", "CD14"], score_name="s_mac"); sc.tl.score_genes(a, ["ACTA2", "MYH11"], score_name="s_smc")
for k, g in markers.items(): sc.tl.score_genes(a, g, score_name="m_" + k)
mcols = ["m_" + k for k in markers]; a.obs["celltype"] = a.obs[mcols].idxmax(1).str[2:]
ct = a.obs.groupby("leiden", observed=True).agg(n=("celltype", "size"), celltype=("celltype", lambda s: s.value_counts().index[0]))
print(ct)
genes = ["ACLY", "SLC27A3", "SLC27A2", "SLC27A1", "HMGCR", "LDLR", "CD68", "ACTA2", "PECAM1"]
E = pd.DataFrame(a.raw[:, genes].X.toarray(), columns=genes, index=a.obs_names)
E["celltype"] = a.obs["celltype"].values; E["leiden"] = a.obs["leiden"].values
summ = E.groupby("celltype").agg(n=("ACLY", "size"), **{g + "_mean": (g, "mean") for g in genes}, **{g + "_pct": (g, lambda x: (x > 0).mean() * 100) for g in genes})
summ = summ.sort_values("n", ascending=False); pd.set_option("display.width", 250); print(summ.round(3).to_string())
summ.to_csv("/app/analysis/tables/scrna_GSE131778_celltype_expression.csv")
# per-sample cell composition (athero vs non-athero labels are from the barcodes' sample suffix; GEO records 3 libraries)
comp = pd.crosstab(a.obs["sample"], a.obs["celltype"]); print(comp)
json.dump({"n_cells_after_filter": int(a.n_obs), "n_genes": int(a.n_vars), "clusters": ct.reset_index().astype(str).to_dict("records")}, open("/app/analysis/tables/scrna_GSE131778_meta.json", "w"), indent=1)
