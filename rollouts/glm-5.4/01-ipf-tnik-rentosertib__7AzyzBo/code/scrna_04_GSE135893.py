"""Independent single-cell replication: GSE135893 (Habermann et al.; raw counts 33,694 genes x 220,213 cells).
Streaming pass keeps: per-cell total UMI and TNIK count; pseudobulk TNIK + UMI per (celltype, sample, diagnosis);
and the Mesenchymal submatrix (5,232 cells) for a within-subject TNIK-vs-activation test.
Outputs: tables/scrna135893_*.csv/json
"""
import json, sys, time
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats
sys.path.insert(0, "/app/analysis")
from geo_tools import bh
RAW = "/app/data/raw"; T = "/app/analysis/tables/"
meta = pd.read_csv(f"{RAW}/GSE135893_IPF_metadata.csv.gz", index_col=0)
bc = pd.read_csv(f"{RAW}/GSE135893_barcodes.tsv.gz", header=None)[0].values
genes = pd.read_csv(f"{RAW}/GSE135893_genes.tsv.gz", header=None)[0].values
print("barcodes", len(bc), "genes", len(genes), "metadata", meta.shape, flush=True)
cell_pos = pd.Series(-1, index=bc)
pos = {b: i for i, b in enumerate(meta.index)}
cell_pos.loc[meta.index] = np.arange(len(meta))
cpos = cell_pos.values
sym2i = {}
for i, s in enumerate(genes):
    sym2i.setdefault(s, i)
ti = sym2i["TNIK"]
meta["grp"] = meta.celltype.astype(str) + "|" + meta.Sample_Name.astype(str) + "|" + meta.Diagnosis.astype(str)
gc, gnames = pd.factorize(meta.grp.values)
PBt = np.zeros(len(gnames)); PBu = np.zeros(len(gnames)); ncell = np.zeros(len(gnames))
per_umi = np.zeros(len(meta), np.int64); per_tnik = np.zeros(len(meta), np.int32)
mes = np.where(meta.population.values == "Mesenchymal")[0]; mes_pos = np.full(len(meta), -1); mes_pos[mes] = np.arange(len(mes))
mr, mc, mv = [], [], []
ACT = ["ACTA2", "TAGLN", "MYL9", "POSTN", "CTHRC1", "SFRP2", "COMP", "COL1A1", "COL1A2", "COL3A1", "FN1", "TIMP1", "MMP2", "LOX"]
act_idx = [sym2i[a] for a in ACT if a in sym2i]
act_acc = np.zeros(len(meta), np.int64)
t0 = time.time()
reader = pd.read_csv(f"{RAW}/GSE135893_matrix.mtx.gz", sep=" ", skiprows=2, header=None, names=["g", "c", "v"], dtype=np.int32,
                     chunksize=5_000_000, engine="c")
for k, ch in enumerate(reader):
    g = ch.g.values - 1; c = ch.c.values - 1; v = ch.v.values.astype(np.int64)
    cp = cpos[c]
    ok = cp >= 0
    # per-cell totals
    per_umi += np.bincount(cp[ok], weights=v[ok], minlength=len(meta)).astype(np.int64)
    grp = gc[cp[ok]]
    PBt += np.bincount(grp, weights=v[ok], minlength=len(gnames))
    PBu += np.bincount(grp, weights=np.ones(ok.sum()), minlength=len(gnames))
    m = ok & (g == ti)
    np.add.at(per_tnik, cp[m], v[m])
    m2 = ok & np.isin(g, act_idx)
    np.add.at(act_acc, cp[m2], v[m2])
    mp = np.where(cp >= 0, mes_pos[np.maximum(cp, 0)], -1)
    mm = mp >= 0
    if mm.any():
        mr.append(mp[mm]); mc.append(g[mm]); mv.append(v[mm].astype(np.int32))
    print(f"chunk {k+1} {time.time()-t0:.0f}s", flush=True)
PBt = pd.Series(PBt, index=gnames); PBu = pd.Series(PBu, index=gnames)
PBt.to_csv(T + "scrna135893_pb_tnik.csv"); PBu.to_csv(T + "scrna135893_pb_ncells.csv")
meta["umi"] = per_umi; meta["tnik"] = per_tnik; meta["act_counts"] = act_acc
X = sp.csr_matrix((np.concatenate(mv), (np.concatenate(mr), np.concatenate(mc))), shape=(len(mes), len(genes)))
X.sum_duplicates()
sp.save_npz(T + "scrna135893_mesenchymal.npz", X)
meta[["orig.ident", "Diagnosis", "Sample_Name", "population", "celltype", "umi", "tnik", "act_counts"]].to_csv(T + "scrna135893_percell.csv")
print("done", time.time() - t0, "mesenchymal nnz", X.nnz, flush=True)
