import pandas as pd, numpy as np, json
def clump(df, R, idx, pcol, r2th=0.1):
    d=df[df.key.isin(idx.index)].copy().sort_values(pcol)
    chosen=[]
    for _,r in d.iterrows():
        i=idx[r.key]
        if all(R[i,idx[c.key]]**2 < r2th for c in chosen):
            chosen.append(r)
    return pd.DataFrame(chosen)
res={}
for gene in ["ACLY","HMGCR","ALB"]:
    z=np.load(f"data/ld1kg_{gene}.npz",allow_pickle=True)
    keys=list(z["keys"]); M=z["mat"]
    X=(M-M.mean(1,keepdims=True))/np.sqrt(M.var(1,keepdims=True))
    R=np.nan_to_num(np.corrcoef(X)); idx=pd.Series(dict(zip(keys,range(len(keys)))))
    df=pd.read_csv(f"outputs/merged_{gene}.tsv",sep="\t")
    cl=clump(df,R,idx,"ldl_p")
    print("====",gene,"independent LDL signals (r2<0.1):",len(cl))
    for _,r in cl.head(10).iterrows():
        pos=int(r.key.split(":")[1])
        print(f"  pos {pos} {r.rsid:12s} LDL p={r.ldl_p:.2g} b={r.ldl_beta:+.4f} | CADp={r.cad_p_I9_CORATHER:.3g} b={r.cad_beta_I9_CORATHER:+.4f} | eQTLp={r.eqtl_p:.2g} b={r.eqtl_beta:+.3f}")
    res[gene]=cl[["key","rsid","ldl_p","ldl_beta","cad_p_I9_CORATHER","cad_beta_I9_CORATHER","eqtl_p","eqtl_beta"]].to_dict("records")
json.dump(res, open("outputs/ldl_clumps.json","w"), indent=1)
