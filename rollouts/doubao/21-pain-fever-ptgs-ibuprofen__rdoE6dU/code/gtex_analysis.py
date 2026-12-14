import pandas as pd, numpy as np
g=pd.read_csv("gtex/median_tpm.gct",sep="\t",skiprows=2)
g["gene"]=g["Description"].str.upper()
tissues=[c for c in g.columns if c not in ("Name","Description","gene")]
for target in ["PTGS1","PTGS2","PTGES","PTGER3","TNF","TLR4","ACTB"]:
    r=g[g.gene==target]
    if r.empty: print(target,"not found"); continue
    v=r.iloc[0][tissues].astype(float)
    print("="*70); print(target,"| n tissues:",len(v),"| median across tissues:",round(float(v.median()),3),"TPM")
    top=v.sort_values(ascending=False).head(10)
    for t,val in top.items(): print(f"  {val:8.3f}  {t}")
    for t in ["Brain - Hypothalamus","Brain - Spinal cord (cervical c-1)","Brain - Frontal Cortex (BA9)","Whole Blood","Cells - Cultured fibroblasts","Adipose - Subcutaneous","Artery - Tibial","Nerve - Tibial"]:
        if t in v.index: print(f"  {v[t]:8.3f}  {t}")
# percentile rank of each target within each key tissue
key=["Brain - Hypothalamus","Brain - Spinal cord (cervical c-1)","Whole Blood","Nerve - Tibial","Cells - Cultured fibroblasts"]
mat=g.set_index("gene")[tissues].astype(float)
print("\nPercentile rank across 56k genes in key tissues:")
for t in key:
    col=mat[t].dropna()
    for target in ["PTGS1","PTGS2"]:
        pr=100*(col<col[target]).mean()
        print(f"  {t:42s} {target}: {col[target]:.3f} TPM, {pr:.1f}th percentile")
