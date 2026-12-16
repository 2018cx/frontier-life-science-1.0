import numpy as np, pandas as pd
from scipy import stats
M=np.load("/app/analysis/depmap/crispr_wide.npy")
genes=pd.read_csv("/app/analysis/depmap/crispr_genes.csv")["gene"].values
lines=pd.read_csv("/app/analysis/depmap/crispr_lines.csv")["depmap_id"].values
md=pd.read_csv("/app/analysis/depmap/metadata_22Q2.csv")
print("matrix",M.shape,"n NaN",int(np.isnan(M).sum()))
gi={g:i for i,g in enumerate(genes)}
li={l:i for i,l in enumerate(lines)}
md=md[md["depmap_id"].isin(li)].copy()
md["cml_bcrabl1"]=md["Cellosaurus_NCIt_disease"].astype(str).str.contains("BCR-ABL1 positive",case=False,na=False)
md["cml_any"]=md["subtype_disease"].astype(str).str.contains("Chronic Myelogenous Leukemia",case=False,na=False)
def dep(g):
    return pd.Series(M[gi[g], [li[d] for d in md["depmap_id"]]], index=md.index)
for g in ["ABL1","ABL2","SRC","KIT","PDGFRB","PDGFRA","CSF1R","DDR1","RET","BCR","FLT3","NTRK1","EPHA2"]:
    md["dep_"+g]=dep(g).values
print("\n=== CML / BCR-ABL1 annotated lines: ABL1 dependency ===")
cols=["depmap_id","cell_line_name","subtype_disease","Cellosaurus_NCIt_disease","dep_ABL1","dep_ABL2","dep_BCR","dep_SRC","dep_KIT"]
sub=md[md["cml_bcrabl1"]].sort_values("dep_ABL1")
print(sub[cols].to_string(index=False))
print("\n=== all lines with dep_ABL1 < -0.5 (n=%d) ==="%((md["dep_ABL1"]<-0.5).sum()))
s=md[md["dep_ABL1"]<-0.5].sort_values("dep_ABL1")
print(s[cols].to_string(index=False))
a=md.loc[md["cml_bcrabl1"],"dep_ABL1"].dropna().values
b=md.loc[~md["cml_bcrabl1"],"dep_ABL1"].dropna().values
print("\nABL1: BCR-ABL1+ n=%d median=%.3f | others n=%d median=%.3f"%(len(a),np.median(a),len(b),np.median(b)))
u,p=stats.mannwhitneyu(a,b,alternative="less")
print("Mann-Whitney U=%.1f p=%.3g  (one-sided, BCR-ABL1+ more negative)"%(u,p))
print("rank-biserial r=%.3f"%(1-2*u/(len(a)*len(b))))
print("min ABL1 dep among BCR-ABL1+ lines: %.3f (%s)"%(a.min(), md.loc[md["cml_bcrabl1"]].sort_values("dep_ABL1").iloc[0]["cell_line_name"]))
print("overall ABL1 distribution: mean %.3f sd %.3f ; fraction < -0.5: %.4f ; 1st percentile %.3f"%(b.mean(),b.std(),(b<-0.5).mean(),np.percentile(b,1)))
# control genes: same test
for g in ["ABL2","SRC","KIT","PDGFRB","BCR"]:
    a2=md.loc[md["cml_bcrabl1"],"dep_"+g].dropna().values; b2=md.loc[~md["cml_bcrabl1"],"dep_"+g].dropna().values
    u2,p2=stats.mannwhitneyu(a2,b2,alternative="less")
    print("%-7s BCR-ABL1+ median %.3f vs others %.3f ; p=%.3g"%(g,np.median(a2),np.median(b2),p2))
md.to_csv("/app/analysis/depmap/depmap_abl1_dependency.csv",index=False)
