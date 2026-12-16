"""Link 1, single-cell: one streaming pass over the GSE136831 raw count matrix
(45,947 genes x 312,928 cells, 692.8M non-zeros; MatrixMarket coordinate integer).
Keeps: (a) pseudobulk counts per (author subclass, subject, disease);
       (b) the full sparse submatrix of Stromal cells (7,542 cells) for independent re-clustering;
       (c) a dense panel of marker genes + per-cell TNIK count for every cell.
Outputs: /app/analysis/tables/scrna_extract.npz
"""
import json, time
import numpy as np, pandas as pd, scipy.sparse as sp

RAW = "/app/data/raw"
meta = pd.read_csv(f"{RAW}/GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz", sep="\t")
bc = pd.read_csv(f"{RAW}/GSE136831_AllCells.cellBarcodes.txt.gz", header=None)[0].values
gtab = pd.read_csv(f"{RAW}/GSE136831_AllCells.GeneIDs.txt.gz", sep="\t")  # has a header line
genes = gtab["Ensembl_GeneID"].str.strip('"').values
gene_sym = gtab["HGNC_EnsemblAlt_GeneID"].str.strip('"').values
assert len(genes) == 45947, len(genes)
assert (meta.CellBarcode_Identity.values == bc).all()
n_cells, n_genes = len(bc), len(genes)
print("cells", n_cells, "genes", n_genes, flush=True)

PANEL = ["TNIK", "ACTA2", "TAGLN", "MYL9", "POSTN", "CTHRC1", "SFRP2", "COMP", "COL1A1", "COL1A2", "COL3A1",
         "COL5A1", "MMP7", "MMP1", "TIMP1", "FN1", "PI16", "LPCAT1", "SLC34A2", "INHBA", "COL15A1", "PDGFRB",
         "RGS5", "ACTA2", "MYH11", "MSLN", "UPK3B", "KRT5", "KRT17", "KRT8", "KRT18", "SFTPC", "SFTPA1", "SFTPA2",
         "AGER", "SCGB1A1", "FOXJ1", "MUC5AC", "MUC5B", "PECAM1", "VWF", "LYVE1", "PROX1", "PTPRC", "CD3D", "CD3E",
         "CD2", "NKG7", "GNLY", "MS4A1", "CD79A", "JCHAIN", "MZB1", "CD68", "C1QA", "C1QB", "MARCO", "FABP4",
         "PPARG", "SPP1", "CHI3L1", "MATK", "LILRB1", "FCN1", "S1008", "S1009", "CD14", "LYZ", "TPSAB1", "CPA3",
         "KIT", "COL4A1", "COL4A2", "PECAM1", "HBB", "PTPRC", "EPCAM", "NKX2-1", "SOX9", "SOX2", "SOX10", "TWIST1",
         "SNAI2", "ZEB1", "TGFB1", "TGFBR1", "TGFBR2", "SERPINE1", "CCN2", "MMP2", "MMP9", "MMP14", "VIM",
         "CDH1", "CDH2", "KRT19", "KRT7", "SCGB3A2", "LAMP3", "NR4A1", "JUN", "FOS", "MKI67", "TOP2A"]
PANEL = list(dict.fromkeys(PANEL))
sym2i = {}
for i, s in enumerate(gene_sym):
    sym2i.setdefault(s, i)
panel_idx = np.array([sym2i[g] for g in PANEL if g in sym2i])
panel_names = [g for g in PANEL if g in sym2i]
is_panel = np.zeros(n_genes, bool); is_panel[panel_idx] = True
panel_pos = np.full(n_genes, -1); panel_pos[panel_idx] = np.arange(len(panel_idx))

# group key for pseudobulk
meta["grp"] = (meta.Subclass_Cell_Identity.astype(str) + "|" + meta.Subject_Identity.astype(str) + "|" + meta.Disease_Identity.astype(str))
grp_codes, grp_names = pd.factorize(meta.grp.values)
n_grp = len(grp_names)
stromal = np.where(meta.CellType_Category.values == "Stromal")[0]
stromal_pos = np.full(n_cells, -1); stromal_pos[stromal] = np.arange(len(stromal))
panel_dense = np.zeros((n_cells, len(panel_idx)), np.int32)
tnik_i = sym2i["TNIK"]
tnik_count = np.zeros(n_cells, np.int32)
acc = sp.csr_matrix((n_grp, n_genes), dtype=np.int64)
st_rows, st_cols, st_vals = [], [], []

t0 = time.time()
reader = pd.read_csv(f"{RAW}/GSE136831_RawCounts_Sparse.mtx.gz", sep=" ", skiprows=2, header=None,
                     names=["g", "c", "v"], dtype=np.int32, chunksize=25_000_000, engine="c")
nchunk = 0
for ch in reader:
    g = ch.g.values - 1; c = ch.c.values - 1; v = ch.v.values.astype(np.int64)
    acc = acc + sp.coo_matrix((v, (grp_codes[c], g)), shape=(n_grp, n_genes)).tocsr()
    m = is_panel[g]
    if m.any():
        panel_dense[c[m], panel_pos[g[m]]] = v[m]
    mt = g == tnik_i
    if mt.any():
        tnik_count[c[mt]] = v[mt]
    ms = stromal_pos[c] >= 0
    if ms.any():
        st_rows.append(stromal_pos[c[ms]]); st_cols.append(g[ms]); st_vals.append(v[ms].astype(np.int32))
    nchunk += 1
    print(f"chunk {nchunk}: {time.time()-t0:.0f}s", flush=True)
stromal_X = sp.csr_matrix((np.concatenate(st_vals), (np.concatenate(st_rows), np.concatenate(st_cols))),
                          shape=(len(stromal), n_genes))
stromal_X.sum_duplicates()
np.savez_compressed("/app/analysis/tables/scrna_extract.npz", pb_data=acc.data, pb_indices=acc.indices, pb_indptr=acc.indptr,
                    pb_shape=np.array(acc.shape), grp_names=np.array(grp_names), st_data=stromal_X.data,
                    st_indices=stromal_X.indices, st_indptr=stromal_X.indptr, st_shape=np.array(stromal_X.shape),
                    stromal_cells=stromal, panel=panel_dense, panel_names=np.array(panel_names), tnik_count=tnik_count,
                    genes=genes, gene_sym=gene_sym)
print("done", time.time() - t0, "s; stromal nnz", stromal_X.nnz, "pseudobulk groups", n_grp, flush=True)
