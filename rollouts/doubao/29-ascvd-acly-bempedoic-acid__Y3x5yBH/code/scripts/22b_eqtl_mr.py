import json, pandas as pd, numpy as np
from scipy.stats import norm, binomtest
df=pd.read_csv("outputs/merged_ACLY.tsv",sep="\t")
ind=json.load(open("data/gtex_v8_alltiss_indep_ACLY.json"))
z=np.load("data/ld1kg_ACLY.npz",allow_pickle=True)
keys=list(z["keys"]); M=z["mat"]
v=M.var(1,keepdims=True); v[v==0]=np.nan
R=np.nan_to_num(np.corrcoef((M-M.mean(1,keepdims=True))/np.sqrt(v)))
idx=pd.Series(dict(zip(keys,range(len(keys)))))
rows=[]
for r in ind:
    rs=r["snpId"]; m=df[(df.rsid==rs)|(df.eqtl_rsid==rs)]
    if not len(m): continue
    x=m.iloc[0]; zsc=norm.isf(r["pValue"]/2)*np.sign(r["nes"]); se_eq=abs(r["nes"]/zsc)
    rows.append({"rsid":rs,"tissue":r["tissueSiteDetailId"],"key":x.key,"maf":r["maf"],
                 "eqtl_nes":r["nes"],"eqtl_se":se_eq,"ldl_b":x.ldl_beta,"ldl_se":x.ldl_se,
                 "cad_b":x.cad_beta_I9_CORATHER,"cad_se":x.cad_se_I9_CORATHER,
                 "cad_b2":x.cad_beta_I9_CHD,"cad_se2":x.cad_se_I9_CHD})
t=pd.DataFrame(rows).drop_duplicates("key")
t["i"]=[idx[k] if k in idx.index else -1 for k in t.key]
t=t.sort_values("maf",ascending=False)
keep=[]
for _,r in t.iterrows():
    if r.i<0: continue
    if all(R[r.i,kk]**2<0.2 for kk in keep): keep.append(r.i)
cl=t[t.i.isin(keep)].copy()
def ivw(d,bx,by,sy):
    w=1/d[sy]**2; ratios=d[by]/d[bx]
    b=(w*ratios).sum()/w.sum(); se=np.sqrt(1/w.sum()); p=2*norm.sf(abs(b/se))
    return b,se,p
res={}
for label,d in [("all_indep",cl),("common_maf_ge_0.05",cl[cl.maf>=0.05])]:
    print("====",label,"n=",len(d))
    for oc,b,s in [("LDL","ldl_b","ldl_se"),("CAD_CORATHER","cad_b","cad_se"),("CAD_CHD","cad_b2","cad_se2")]:
        biv,se,p=ivw(d,"eqtl_nes",b,s)
        # sign concordance of per-SNP ratios
        signs=np.sign(d.eqtl_nes*d[b]); conc=int((signs>0).sum())
        bp=binomtest(conc,len(d),0.5,alternative="greater").pvalue
        print(f"  {oc:13s} IVW b={biv:+.4f} se={se:.4f} p={p:.4f} | ratio sign concordant {conc}/{len(d)} binom p={bp:.3f}")
        res[f"{label}_{oc}"]={"ivw_b":biv,"ivw_se":se,"ivw_p":p,"concordant":conc,"n":len(d),"binom_p":bp}
# per-SNP Wald for the common set for traceability
print("\nper-SNP Wald ratios (CAD CORATHER per expression unit):")
for _,r in cl[cl.maf>=0.05].iterrows():
    print(f"  {r.rsid:12s} {r.tissue:24s} ratio={r.cad_b/r.eqtl_nes:+.4f} LDL ratio={r.ldl_b/r.eqtl_nes:+.5f}")
json.dump(res, open("outputs/eqtl_mr_results.json","w"), indent=1)
cl.to_csv("outputs/acly_eqtl_mr_instruments.tsv",sep="\t",index=False)
