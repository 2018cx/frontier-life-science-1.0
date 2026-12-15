import pandas as pd, numpy as np, json
from scipy.stats import norm
GENE_REGION={"ACLY":(41866916,41930551),"HMGCR":(75336329,75364241),"ALB":(73397114,73426607)}
def load(gene):
    z=np.load(f"data/ld1kg_{gene}.npz",allow_pickle=True); keys=list(z["keys"]); M=z["mat"]
    v=M.var(1,keepdims=True); v[v==0]=np.nan
    R=np.nan_to_num(np.corrcoef((M-M.mean(1,keepdims=True))/np.sqrt(v)))
    idx=pd.Series(dict(zip(keys,range(len(keys)))))
    df=pd.read_csv(f"outputs/merged_{gene}.tsv",sep="\t")
    return df,R,idx
def clump(df,R,idx,pcol,thr,r2th=0.1):
    d=df[(df.key.isin(idx.index))&(df[pcol]<thr)].sort_values(pcol); keep=[]
    for _,r in d.iterrows():
        i=idx[r.key]
        if all(R[i,idx[k]]**2<r2th for k in keep): keep.append(r.key)
    return df[df.key.isin(keep)].copy()
def mr_ivw(d,bx,sx,by,sy):
    bx=sx if False else d[bx].values; by=d[by].values; sy=d[sy].values
    w=bx**2/sy**2
    b=(w*(by/bx)).sum()/w.sum(); se=np.sqrt(1/w.sum()); p=2*norm.sf(abs(b/se))
    return b,se,p
def mr_egger(d,bx,by,sy):
    x=d[bx].values; y=d[by].values; w=1/d[sy].values**2
    X=np.column_stack([np.ones_like(x),x]); W=np.diag(w)
    beta=lambda: None
    XtWX=X.T@W@X; cov=np.linalg.inv(XtWX); B=cov@(X.T@W@y)
    se=np.sqrt(np.diag(cov))
    return B[1],se[1],2*norm.sf(abs(B[1]/se[1])),B[0],se[0]
out={}
for gene,(glo,ghi) in GENE_REGION.items():
    df,R,idx=load(gene)
    pos=df.key.str.split(":",expand=True)[1].astype(int)
    df=df[(pos>=glo-250000)&(pos<=ghi+250000)]
    cl=clump(df,R,idx,"ldl_p",5e-8)
    print("====",gene,"GWS LDL instruments in +/-250kb:",len(cl))
    if len(cl)<2:
        print("  (too few for IVW; n=%d)"%len(cl))
    for tag,by,sy in [("CORATHER","cad_beta_I9_CORATHER","cad_se_I9_CORATHER"),("CHD","cad_beta_I9_CHD","cad_se_I9_CHD")]:
        if len(cl)>=2:
            b,se,p=mr_ivw(cl,"ldl_beta","ldl_se",by,sy)
            eb,ese,ep,intc,ise=mr_egger(cl,"ldl_beta",by,sy)
            print(f"  LDL->{tag:9s} IVW b={b:+.4f} se={se:.4f} p={p:.4f} | Egger b={eb:+.4f} p={ep:.3f} intercept={intc:+.4f}")
            out[f"{gene}_{tag}"]={"n":len(cl),"ivw_b":b,"ivw_se":se,"ivw_p":p,"egger_b":eb,"egger_p":ep}
    # F-statistic proxy: mean chi2 of instruments on LDL
    f=(cl.ldl_beta/cl.ldl_se)**2
    print("  mean instrument chi2(LDL)=%.1f min=%.1f"%(f.mean(),f.min()))
json.dump(out, open("outputs/mr_ldl_cad.json","w"), indent=1, default=float)
