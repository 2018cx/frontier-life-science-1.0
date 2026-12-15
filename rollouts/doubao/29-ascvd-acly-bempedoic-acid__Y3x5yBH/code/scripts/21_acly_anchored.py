import pandas as pd, numpy as np, json
GENE_REGION={"ACLY":(17,41866916,41930551),"HMGCR":(5,75336329,75364241),"ALB":(4,73397114,73426607)}
def load(gene):
    z=np.load(f"data/ld1kg_{gene}.npz",allow_pickle=True); keys=list(z["keys"]); M=z["mat"]
    v=M.var(1,keepdims=True); v[v==0]=np.nan
    X=(M-M.mean(1,keepdims=True))/np.sqrt(v)
    R=np.nan_to_num(np.corrcoef(X)); idx=pd.Series(dict(zip(keys,range(len(keys)))))
    df=pd.read_csv(f"outputs/merged_{gene}.tsv",sep="\t")
    return df,R,idx
def clump(df,R,idx,pcol,thr=5e-8,r2th=0.1):
    d=df[(df.key.isin(idx.index))&(df[pcol]<thr)].sort_values(pcol)
    chosen=[]
    for _,r in d.iterrows():
        i=idx[r.key]
        if all(R[i,idx[c.key]]**2<r2th for c in chosen): chosen.append(r)
    return pd.DataFrame(chosen)
for gene,(chrom,glo,ghi) in GENE_REGION.items():
    df,R,idx=load(gene)
    cl=clump(df,R,idx,"ldl_p")
    pos=cl.key.str.split(":",expand=True)[1].astype(int)
    near=cl[(pos>=glo-250000)&(pos<=ghi+250000)]
    print("====",gene,"GWS LDL clumps:",len(cl),"| within gene+/-250kb:",len(near))
    for _,r in near.iterrows():
        p=int(r.key.split(":")[1])
        print(f"  {r.rsid:12s} {p} LDL b={r.ldl_beta:+.4f} p={r.ldl_p:.1e} af={r.ldl_af:.3f} | CAD b={r.cad_beta_I9_CORATHER:+.4f} p={r.cad_p_I9_CORATHER:.3g} | eQTL b={r.eqtl_beta:+.3f} p={r.eqtl_p:.2g}")
    # sign concordance among ACLY-anchored GWS clumps
    if len(near):
        sgn=np.sign(near.ldl_beta.values*near.cad_beta_I9_CORATHER.values)
        conc=(sgn>0).sum(); n=len(near)
        from scipy.stats import binomtest
        bt=binomtest(conc,n,0.5,alternative="greater")
        print(f"  sign concordance LDL~CAD(CORATHER): {conc}/{n} binomial p={bt.pvalue:.4f}")
        sgn2=np.sign(near.ldl_beta.values*near.cad_beta_I9_CHD.values)
        conc2=(sgn2>0).sum(); bt2=binomtest(conc2,n,0.5,alternative="greater")
        print(f"  sign concordance LDL~CAD(CHD): {conc2}/{n} binomial p={bt2.pvalue:.4f}")
