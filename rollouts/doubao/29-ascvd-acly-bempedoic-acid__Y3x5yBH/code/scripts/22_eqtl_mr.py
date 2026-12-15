import json, pandas as pd, numpy as np
from scipy.stats import norm
df=pd.read_csv("outputs/merged_ACLY.tsv",sep="\t")
ind=json.load(open("data/gtex_v8_alltiss_indep_ACLY.json"))
z=np.load("data/ld1kg_ACLY.npz",allow_pickle=True)
keys=list(z["keys"]); M=z["mat"]
v=M.var(1,keepdims=True); v[v==0]=np.nan
R=np.nan_to_num(np.corrcoef((M-M.mean(1,keepdims=True))/np.sqrt(v)))
idx=pd.Series(dict(zip(keys,range(len(keys)))))
rows=[]
for r in ind:
    rs=r["snpId"]
    m=df[(df.rsid==rs)|(df.eqtl_rsid==rs)]
    if not len(m): continue
    x=m.iloc[0]
    zsc=norm.isf(r["pValue"]/2)*np.sign(r["nes"])
    se_eq=abs(r["nes"]/zsc)
    rows.append({"rsid":rs,"tissue":r["tissueSiteDetailId"],"key":x.key,"maf":r["maf"],
                 "eqtl_nes":r["nes"],"eqtl_se":se_eq,"eqtl_p":r["pValue"],
                 "ldl_b":x.ldl_beta,"ldl_se":x.ldl_se,"ldl_p":x.ldl_p,
                 "cad_b":x.cad_beta_I9_CORATHER,"cad_se":x.cad_se_I9_CORATHER,"cad_p":x.cad_p_I9_CORATHER,
                 "cad_b2":x.cad_beta_I9_CHD,"cad_se2":x.cad_se_I9_CHD})
t=pd.DataFrame(rows).drop_duplicates("key")
# LD among mapped instruments
t["i"]=[idx[k] if k in idx.index else -1 for k in t.key]
print("mapped instruments:",len(t))
print(t[["rsid","tissue","maf","eqtl_nes","ldl_b","ldl_p","cad_b","cad_p"]].to_string(index=False))
# clump instruments at r2<0.2 greedily by eqtl_p
t=t.sort_values("eqtl_p"); keep=[]
for _,r in t.iterrows():
    if r.i<0: continue
    if all(R[r.i,kk]**2<0.2 for kk in keep): keep.append(r.i)
cl=t[t.i.isin(keep)].copy()
print("\nindependent after r2<0.2 clump:",len(cl))
print(cl[["rsid","tissue","maf","eqtl_nes","ldl_b","ldl_p","cad_b","cad_p"]].to_string(index=False))
# IVW MR: outcome beta on exposure nes
def ivw(d,bx,sx,by,sy):
    w=1/d[sy]**2
    ratios=d[by]/d[bx]
    biv=(w*ratios).sum()/w.sum()
    seiv=np.sqrt(1/w.sum())
    z=biv/seiv; p=2*norm.sf(abs(z))
    return biv,seiv,p
for outcome,bs,ss in [("LDL","ldl_b","ldl_se"),("CAD_CORATHER","cad_b","cad_se"),("CAD_CHD","cad_b2","cad_se2")]:
    b,se,p=ivw(cl,"eqtl_nes","eqtl_se",bs,ss)
    print(f"IVW eQTL-MR {out}: beta={b:+.4f} se={se:.4f} p={p:.4f} (n={len(cl)})")
cl.to_csv("outputs/acly_eqtl_mr_instruments.tsv",sep="\t",index=False)
