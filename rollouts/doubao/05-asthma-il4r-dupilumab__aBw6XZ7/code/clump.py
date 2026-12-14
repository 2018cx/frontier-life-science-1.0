import numpy as np, pandas as pd
d=np.load("ref/eur_ld_wide.npz")
pos,ref,alt,ids,G=d["pos"],d["ref"],d["alt"],d["ids"],d["G"]
refmap={(int(p),r,a):i for i,(p,r,a) in enumerate(zip(pos,ref,alt))}
def get_idx(p,r,a):
    return refmap.get((int(p),r,a), refmap.get((int(p),a,r)))
def r2(i,j):
    x=G[i]-G[i].mean(); y=G[j]-G[j].mean()
    return float((x*y).sum()/np.sqrt((x*x).sum()*(y*y).sum()))**2

eq=pd.read_csv("eqtl/IL4R_gtexv10_blood.tsv", sep="\t")
eq=eq[eq.type=="SNP"].copy()
eq["maf"]=pd.to_numeric(eq.maf); eq["pvalue"]=pd.to_numeric(eq.pvalue)
eq["beta"]=pd.to_numeric(eq.beta); eq["se"]=pd.to_numeric(eq.se)
eq=eq[eq.maf>=0.01]
cand=eq[eq.pvalue<1e-4].sort_values("pvalue").reset_index(drop=True)
print("candidate SNPs p<1e-4:", len(cand))
selected=[]; selected_idx=[]; selected_pos=[]
for _,r in cand.iterrows():
    i=get_idx(r.position,r.ref,r.alt)
    if i is None: continue
    ok=True
    for k,j in enumerate(selected_idx):
        if abs(int(r.position)-selected_pos[k])<=500000 and r2(i,j)>=0.1:
            ok=False; break
    if ok:
        selected.append(r); selected_idx.append(i); selected_pos.append(int(r.position))
sel=pd.DataFrame(selected)
sel["F"]=(sel.beta/sel.se)**2
cols=["rsid","position","ref","alt","maf","beta","se","pvalue","F"]
print("\nIndependent instruments (r2<0.1 within 500kb):")
print(sel[cols].to_string(index=False))
sel[cols].to_csv("eqtl/independent_instruments.tsv", sep="\t", index=False)
