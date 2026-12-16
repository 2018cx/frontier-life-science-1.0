"""Where does GLS sit among all genes in its association with astrocyte reactivity and with the
neuronal excitotoxicity module? (vectorised Spearman over the full transcriptome)"""
import sys; sys.path.insert(0,'/app/analysis/src')
import pandas as pd, numpy as np, json
from scipy import stats
from bulk_utils import REACTIVE, EXCITO, NEURONAL

OUT="/app/analysis/tables/"
def rank_corr(X, y):
    """Spearman of every row of X (genes x samples) with vector y."""
    Xr=np.apply_along_axis(stats.rankdata, 1, X)
    yr=stats.rankdata(y)
    Xc=Xr-Xr.mean(axis=1, keepdims=True); yc=yr-yr.mean()
    denom=np.sqrt((Xc**2).sum(axis=1)*(yc**2).sum())+1e-12
    return (Xc*yc).sum(axis=1)/denom

def run(name, X, mapping):
    mp=mapping.copy(); mp["probe"]=mp.probe.astype(str)
    mp=mp[mp.probe.isin(X.index.astype(str))]
    means=X.loc[mp.probe.unique()].mean(axis=1)
    best=mp.assign(mean=mp.probe.map(means)).sort_values("mean",ascending=False).drop_duplicates("symbol")
    G=X.loc[best.probe.values].copy(); G.index=best.symbol.values
    G=G[G.index.notna()]
    Z=(G.sub(G.mean(axis=1),axis=0)).div(G.std(axis=1),axis=0)
    out={}
    for modname, genes in [("reactivity",REACTIVE),("excitotoxicity",EXCITO),("neuronal",NEURONAL)]:
        present=[g for g in genes if g in Z.index]
        # module score computed without GLS (GLS is not in REACTIVE/NEURONAL; it is excluded from EXCITO by construction)
        score=Z.loc[present].mean(axis=0).values
        r=rank_corr(G.values, score)
        s=pd.Series(r, index=G.index).sort_values(ascending=False)
        g_rank=int(s.index.get_loc("GLS"))+1 if "GLS" in s.index else None
        out[modname]=dict(n_genes=int(len(s)), GLS_spearman=float(s.get("GLS", np.nan)), GLS_rank=g_rank,
                          pct_rank=float(100*(1-g_rank/len(s))) if g_rank else None,
                          top5=s.head(5).round(3).to_dict(), bottom5=s.tail(5).round(3).to_dict(),
                          module_genes_used=present)
        print(f"{name} | {modname}: GLS spearman={out[modname]['GLS_spearman']:.3f}, rank {g_rank}/{len(s)} "
              f"({out[modname]['pct_rank']:.1f}th percentile from the bottom), top5={out[modname]['top5']}")
    return out

res={}
X13=pd.read_pickle(OUT+"GSE131617_expr.pkl"); X13.index=X13.index.astype(str)
res["GSE131617"]=run("GSE131617", X13, pd.read_pickle(OUT+"GPL5175_probe2gene.pkl"))
X11=pd.read_pickle(OUT+"GSE118553_processed_expr.pkl"); X11.index=X11.index.astype(str)
ann=pd.read_pickle(OUT+"GPL10558_annot.pkl")
mp=ann[["ID","Symbol"]].dropna().rename(columns={"ID":"probe","Symbol":"symbol"})
mp=mp[mp.symbol.astype(str).str.strip()!=""]
res["GSE118553"]=run("GSE118553", X11, mp)
json.dump(res, open(OUT+"GLS_gene_rank_context.json","w"), indent=1, default=float)
print("\nDONE")
