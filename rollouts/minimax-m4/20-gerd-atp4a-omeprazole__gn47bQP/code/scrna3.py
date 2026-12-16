"""Fixed/extended co-expression analysis (GSE302888, normal human gastric mucosa)."""
import glob, numpy as np, pandas as pd, scipy.io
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

markers = {"parietal":["ATP4A","ATP4B","CA2","SLC4A2","KCNQ1","KCNE2","CBLIF","AQP4"],
           "receptor":["HRH2","CCKBR","CHRM3"],
           "foveolar":["MUC5AC","TFF1"], "mucous":["MUC6","TFF2"],
           "endocrine":["CHGA","SST","GHRL"], "immune":["PTPRC"], "stromal":["COL1A1"], "endothelial":["PECAM1"],
           "other ATPase":["ATP1A1","ATP1B1"]}
allg = [g for v in markers.values() for g in v]

for sample in ["Normal-G","Non-IM"]:
    F,X = load(sample)
    C = counts_for(F,X,allg)
    tot = np.asarray(X.sum(axis=0)).ravel()
    a4a, a4b = C["ATP4A"], C["ATP4B"]
    par = (a4a>=5)|(a4b>=5); other = ~par
    print(f"\n{'='*95}\n### {sample}: {X.shape[1]} cells ; parietal-like (ATP4A>=5 or ATP4B>=5) = {par.sum()} ({100*par.mean():.1f}%)")
    print(f"  ATP4A>=5 & ATP4B>=5 = {((a4a>=5)&(a4b>=5)).sum()} ; Spearman rho(ATP4A,ATP4B) = {stats.spearmanr(a4a,a4b)[0]:.3f}")
    print(f"  share of all ATP4A UMI in parietal-like cells = {a4a[par].sum()/a4a.sum():.3f} ; ATP4B = {a4b[par].sum()/a4b.sum():.3f}")
    rows=[]
    print(f"    {'gene':9s} {'par%':>6s} {'oth%':>6s} {'ratio':>6s} {'share of UMI in parietal':>25s} {'Fisher p':>10s}")
    for grp, gl in markers.items():
        for g in gl:
            v = C[g]
            if v.sum()==0: continue
            p1 = (v[par]>0).mean(); p2 = (v[other]>0).mean()
            tab = [[int((v[par]>0).sum()), int(par.sum()-(v[par]>0).sum())],
                   [int((v[other]>0).sum()), int(other.sum()-(v[other]>0).sum())]]
            _, pval = stats.fisher_exact(tab)
            share = v[par].sum()/v.sum()
            rows.append(dict(sample=sample, group=grp, gene=g, pct_parietal=100*p1, pct_other=100*p2, ratio=p1/max(p2,1e-9), umi_share_in_parietal=share, p=pval))
            print(f"    {g:9s} {100*p1:5.1f}% {100*p2:5.1f}% {p1/max(p2,1e-9):6.1f} {share:25.3f} {pval:10.2e}")
    pd.DataFrame(rows).to_csv(f"geo/sc/{sample}_marker_enrichment.tsv", sep="\t", index=False)
    # receptor convergence
    rec = ["HRH2","CCKBR","CHRM3"]
    any_rec = np.zeros(X.shape[1], bool); n_rec = np.zeros(X.shape[1], int)
    for g in rec:
        any_rec |= C[g]>0; n_rec += (C[g]>0).astype(int)
    print(f"  receptor convergence in parietal-like cells: any of HRH2/CCKBR/CHRM3 = {100*any_rec[par].mean():.1f}% ; "
          f"all three = {100*(n_rec[par]==3).mean():.1f}% ; mean #receptors = {n_rec[par].mean():.2f}")
    print(f"  in other cells: any = {100*any_rec[other].mean():.1f}% ; all three = {100*(n_rec[other]==3).mean():.1f}% ; mean = {n_rec[other].mean():.2f}")
    # share of receptor UMI in parietal cells
    for g in rec:
        v=C[g]; print(f"    share of all {g} UMI in parietal-like cells = {v[par].sum()/v.sum():.3f} (parietal cells are {100*par.mean():.1f}% of cells)")
