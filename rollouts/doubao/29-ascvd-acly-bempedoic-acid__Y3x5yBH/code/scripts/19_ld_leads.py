import pandas as pd, numpy as np, json
def load_ld(gene):
    z=np.load(f"data/ld1kg_{gene}.npz",allow_pickle=True)
    keys=list(z["keys"]); M=z["mat"]
    af=M.mean(1)/2
    std=np.sqrt(M.var(1,keepdims=True))
    X=(M-M.mean(1,keepdims=True))/np.where(std==0,np.nan,std)
    R=np.corrcoef(X)
    return pd.Series(dict(zip(keys,range(len(keys))))), R, keys, af
for gene in ["ACLY","HMGCR","ALB"]:
    idx,R,keys,af=load_ld(gene)
    df=pd.read_csv(f"outputs/merged_{gene}.tsv",sep="\t")
    def best(sub):
        sub=sub.sort_values("ldl_p"); return sub.iloc[0]
    ldl_all=df.sort_values("ldl_p").iloc[0]
    eqtl_all=df.sort_values("eqtl_p").iloc[0]
    cad_all=df.sort_values("cad_p_I9_CORATHER").iloc[0]
    print("====",gene)
    print(" LDL lead:",ldl_all.key, ldl_all.rsid, "p=%.2g b=%.4f"%(ldl_all.ldl_p,ldl_all.ldl_beta))
    print(" eQTL lead:",eqtl_all.key, eqtl_all.eqtl_rsid, "p=%.2g b=%.3f"%(eqtl_all.eqtl_p,eqtl_all.eqtl_beta))
    print(" CAD lead:",cad_all.key, cad_all.get("fg_rsid_x", cad_all.get("rsid","")), "p=%.2g b=%.4f"%(cad_all.cad_p_I9_CORATHER,cad_all.cad_beta_I9_CORATHER))
    focus=[ldl_all.key,eqtl_all.key,cad_all.key]
    print(" pairwise r2 (1kg EUR):")
    for i in range(len(focus)):
        for j in range(i+1,len(focus)):
            if focus[i] in idx.index and focus[j] in idx.index:
                r=R[idx[focus[i]],idx[focus[j]]]
                print(f"   {focus[i][:28]} ~ {focus[j][:28]}: r2={r**2:.3f} r={r:.3f}")
