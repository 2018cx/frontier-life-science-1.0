"""Co-expression / cell-type specificity analysis of the human gastric scRNA-seq (GSE302888)."""
import glob, numpy as np, pandas as pd, scipy.io, json
from scipy import stats

def load(sample):
    feats = glob.glob(f"geo/sc/*_{sample}_features.tsv.gz")[0]
    mtx = glob.glob(f"geo/sc/*_{sample}_matrix.mtx.gz")[0]
    F = pd.read_csv(feats, sep="\t", header=None, names=["gene_id","symbol","type"])
    X = scipy.io.mmread(mtx).tocsc()
    return F, X

def counts_for(F, X, genes):
    sym2i = {}
    for i,s in enumerate(F["symbol"]): sym2i.setdefault(s, []).append(i)
    return {g: (np.asarray(X[sym2i[g],:].sum(axis=0)).ravel() if g in sym2i else np.zeros(X.shape[1])) for g in genes}

markers = {"parietal":["ATP4A","ATP4B","CA2","SLC4A2","KCNQ1","KCNE2","GIF","PGC","AQP4"],
           "receptor":["HRH2","CCKBR","CHRM3"],
           "foveolar":["MUC5AC","TFF1"], "mucous":["MUC6","TFF2"],
           "endocrine":["CHGA","SST","GHRL"], "immune":["PTPRC"], "stromal":["COL1A1"], "endothelial":["PECAM1"],
           "epithelial":["EPCAM"], "housekeeping":["ATP1A1","ATP1B1"]}
allg = [g for v in markers.values() for g in v]

for sample in ["Normal-G","Non-IM"]:
    F,X = load(sample)
    C = counts_for(F, X, allg)
    tot = np.asarray(X.sum(axis=0)).ravel()
    print(f"\n{'='*90}\n### {sample}: {X.shape[1]} cells")
    a4a, a4b = C["ATP4A"], C["ATP4B"]
    for thr in [1,5]:
        par = (a4a>=thr) | (a4b>=thr)
        print(f"  parietal-like cells (ATP4A>={thr} or ATP4B>={thr}): {par.sum()} ({100*par.mean():.1f}%)")
    par = (a4a>=5) | (a4b>=5)
    other = ~par
    # ATP4A/ATP4B co-expression
    both = ((a4a>=5)&(a4b>=5)).sum()
    print(f"  ATP4A>=5 & ATP4B>=5 cells: {both} ; ATP4A>=5 only: {((a4a>=5)&(a4b<5)).sum()} ; ATP4B>=5 only: {((a4b>=5)&(a4a<5)).sum()}")
    r = stats.spearmanr(a4a, a4b)
    print(f"  Spearman rho(ATP4A UMI, ATP4B UMI) across all cells = {r[0]:.3f} (p={r[1]:.2e})")
    # log-normalised means
    def logn(v): return np.log1p(1e4*v/np.maximum(tot,1))
    print(f"  mean log1p(CP10K): ATP4A parietal={logn(a4a)[par].mean():.2f} vs other={logn(a4a)[other].mean():.3f} ; "
          f"ATP4B parietal={logn(a4b)[par].mean():.2f} vs other={logn(a4b)[other].mean():.3f}")
    print(f"  fraction of all ATP4A UMI in parietal-like cells: {a4a[par].sum()/max(a4a.sum(),1):.3f}")
    print(f"  fraction of all ATP4B UMI in parietal-like cells: {a4b[par].sum()/max(a4b.sum(),1):.3f}")
    print("\n  marker detection (>=1 UMI) in parietal-like vs other cells:")
    print(f"    {'gene':10s} {'parietal %':>11s} {'other %':>9s} {'ratio':>7s} {'p (Fisher)':>11s}")
    rows=[]
    for grp, gl in markers.items():
        for g in gl:
            v = C[g]
            if v.sum()==0:
                print(f"    {g:10s} {'n/a':>11s}"); continue
            p1 = (v[par]>0).mean(); p2 = (v[other]>0).mean()
            tab = [[int((v[par]>0).sum()), int((~v[par]>0).sum())],[int((v[other]>0).sum()), int((~v[other]>0).sum())]]
            _, pval = stats.fisher_exact(tab)
            rows.append(dict(sample=sample, group=grp, gene=g, pct_parietal=100*p1, pct_other=100*p2, ratio=(p1/max(p2,1e-9)), p=pval))
            print(f"    {g:10s} {100*p1:10.1f}% {100*p2:8.1f}% {p1/max(p2,1e-9):7.1f} {pval:11.2e}")
    pd.DataFrame(rows).to_csv(f"geo/sc/{sample}_marker_enrichment.tsv", sep="\t", index=False)
