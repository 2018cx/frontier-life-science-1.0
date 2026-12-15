import pandas as pd, numpy as np, json
from scipy.stats import norm
GENE_REGION={"ACLY":(41866916,41930551),"HMGCR":(75336329,75364241),"ALB":(73397114,73426607)}
def load(gene):
    z=np.load(f"data/ld1kg_{gene}.npz",allow_pickle=True); keys=list(z["keys"]); M=z["mat"]
    v=M.var(1,keepdims=True); v[v==0]=np.nan
    R=np.nan_to_num(np.corrcoef((M-M.mean(1,keepdims=True))/np.sqrt(v)))
    idx=pd.Series(dict(zip(keys,range(len(keys)))))
    return pd.read_csv(f"outputs/merged_{gene}.tsv",sep="\t"),R,idx
def clump(df,R,idx,pcol,thr,r2th=0.1):
    d=df[(df.key.isin(idx.index))&(df[pcol]<thr)].sort_values(pcol); keep=[]
    for _,r in d.iterrows():
        i=idx[r.key]
        if all(R[i,idx[k]]**2<r2th for k in keep): keep.append(r.key)
    return df[df.key.isin(keep)].copy()
def ivw(d,by,sy,bx="ldl_beta"):
    bx=d[bx].values; by=d[by].values; sy=d[sy].values
    w=bx**2/sy**2; b=(w*(by/bx)).sum()/w.sum(); se=np.sqrt(1/w.sum())
    return b,se,2*norm.sf(abs(b/se))
res={}
for gene,(glo,ghi) in GENE_REGION.items():
    df,R,idx=load(gene); pos=df.key.str.split(":",expand=True)[1].astype(int)
    print("====",gene)
    for width in [250000,500000]:
        sub=df[(pos>=glo-width)&(pos<=ghi+width)]
        for thr in [5e-8,1e-5]:
            cl=clump(sub,R,idx,"ldl_p",thr)
            if len(cl)<2:
                print(f"  +/-{width//1000}kb p<{thr:.0e}: n={len(cl)} (insufficient)"); continue
            b1,se1,p1=ivw(cl,"cad_beta_I9_CORATHER","cad_se_I9_CORATHER")
            b2,se2,p2=ivw(cl,"cad_beta_I9_CHD","cad_se_I9_CHD")
            print(f"  +/-{width//1000}kb p<{thr:.0e}: n={len(cl):2d} IVW CORATHER b={b1:+.4f} p={p1:.4f} | CHD b={b2:+.4f} p={p2:.4f}")
            res[f"{gene}_{width}_{thr}"]={"n":len(cl),"b_corather":b1,"p_corather":p1,"b_chd":b2,"p_chd":p2}
    # single lead Wald at tight window
    lead=sub.sort_values("ldl_p").iloc[0]
    w1=lead.cad_beta_I9_CORATHER/lead.ldl_beta; se1=abs(lead.cad_se_I9_CORATHER/lead.ldl_beta)
    print(f"  lead {lead.rsid} LDL b={lead.ldl_beta:+.4f} p={lead.ldl_p:.1e} | Wald CAD/LDL={w1:+.3f} p={2*norm.sf(abs(w1/se1)):.3f} | CADp={lead.cad_p_I9_CORATHER:.3g}")
json.dump(res, open("outputs/mr_variants.json","w"), indent=1, default=float)
