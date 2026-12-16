"""GSE302888 human gastric scRNA-seq: where are ATP4A/ATP4B expressed, and do the upstream
receptors (HRH2, CCKBR, CHRM3) converge on the same cells?"""
import gzip, numpy as np, pandas as pd, scipy.io, scipy.sparse as sp

def load(sample):
    f = f"geo/sc/GSM9112963_{sample}_features.tsv.gz" if sample=="Normal-G" else f"geo/sc/GSM9112964_{sample}_features.tsv.gz"
    import glob
    feats = glob.glob(f"geo/sc/*_{sample}_features.tsv.gz")[0]
    bc = glob.glob(f"geo/sc/*_{sample}_barcodes.tsv.gz")[0]
    mtx = glob.glob(f"geo/sc/*_{sample}_matrix.mtx.gz")[0]
    F = pd.read_csv(feats, sep="\t", header=None, names=["gene_id","symbol","type"])
    B = pd.read_csv(bc, sep="\t", header=None, names=["barcode"])
    X = scipy.io.mmread(mtx).tocsc()      # genes x cells
    return F, B, X

genes = ["ATP4A","ATP4B","CA2","SLC4A2","KCNQ1","KCNE2","GIF","PGC","AQP4","HRH2","CCKBR","CHRM3","GAST",
         "CHGA","MUC5AC","MUC6","GKN1","PTPRC","COL1A1","PECAM1","EPCAM","SST","GHRL","ATP1A1","ATP1B1"]
res = {}
for sample in ["Normal-G","Non-IM","IM","Normal-SI"]:
    F,B,X = load(sample)
    sym2i = {}
    for i,s in enumerate(F["symbol"]):
        sym2i.setdefault(s, []).append(i)
    ncell = X.shape[1]; ngene = X.shape[0]
    tot = np.asarray(X.sum(axis=0)).ravel()
    print(f"\n### {sample}: {ngene} genes x {ncell} cells ; median UMI/cell = {np.median(tot):.0f}")
    counts = {}
    for g in genes:
        idx = sym2i.get(g)
        counts[g] = np.asarray(X[idx,:].sum(axis=0)).ravel() if idx else np.zeros(ncell)
    res[sample] = dict(counts=counts, tot=tot, ncell=ncell)
    for g in ["ATP4A","ATP4B","CA2","HRH2","CCKBR","CHRM3","GAST"]:
        v = counts[g]
        print(f"   {g:7s}: total UMI={int(v.sum()):8d}  cells>=1 UMI: {int((v>0).sum()):6d} ({100*(v>0).mean():.2f}%)  cells>=5: {int((v>=5).sum())}")
    np.save(f"geo/sc/{sample}_counts.npy", np.array([counts[g] for g in genes]))
import json
json.dump(genes, open("geo/sc/panel_genes.json","w"))
