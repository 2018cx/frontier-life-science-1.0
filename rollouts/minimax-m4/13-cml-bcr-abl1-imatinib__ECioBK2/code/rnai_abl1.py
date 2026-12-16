import numpy as np, pandas as pd
from scipy import stats
M=np.load("/app/analysis/depmap/rnai_19Q3_wide.npy")
genes=pd.read_csv("/app/analysis/depmap/rnai_19Q3_wide_genes.csv")["gene"].values
lines=pd.read_csv("/app/analysis/depmap/rnai_19Q3_wide_lines.csv")["depmap_id"].values
md=pd.read_csv("/app/analysis/depmap/metadata_22Q2.csv")
gi={g:i for i,g in enumerate(genes)}; li={l:i for i,l in enumerate(lines)}
md=md[md["depmap_id"].isin(li)].copy()
md["cml_bcrabl1"]=md["Cellosaurus_NCIt_disease"].astype(str).str.contains("BCR-ABL1 positive",case=False,na=False)
for g in ["ABL1","ABL2","BCR","SRC"]:
    md["dep_"+g]=[M[gi[g], li[d]] if d in li else np.nan for d in md["depmap_id"]]
sub=md[md["cml_bcrabl1"]].sort_values("dep_ABL1")
print("=== RNAi (DEMETER2, DepMap 19Q3) BCR-ABL1+ lines ===")
print(sub[["depmap_id","cell_line_name","dep_ABL1","dep_ABL2","dep_BCR","dep_SRC"]].to_string(index=False))
a=md.loc[md["cml_bcrabl1"],"dep_ABL1"].dropna().values
b=md.loc[~md["cml_bcrabl1"],"dep_ABL1"].dropna().values
u,p=stats.mannwhitneyu(a,b,alternative="less")
print("\nRNAi ABL1: BCR-ABL1+ n=%d median %.3f | others n=%d median %.3f ; U=%.1f p=%.3g ; rank-biserial %.3f"%(len(a),np.median(a),len(b),np.median(b),u,p,1-2*u/(len(a)*len(b))))
print("others: fraction with ABL1 RNAi effect < -0.5: %.4f ; 1st pct %.3f"%((b<-0.5).mean(),np.percentile(b,1)))
for g in ["ABL2","BCR","SRC"]:
    a2=md.loc[md["cml_bcrabl1"],"dep_"+g].dropna().values; b2=md.loc[~md["cml_bcrabl1"],"dep_"+g].dropna().values
    u2,p2=stats.mannwhitneyu(a2,b2,alternative="less")
    print("%-5s BCR-ABL1+ median %.3f vs others %.3f ; p=%.3g"%(g,np.median(a2),np.median(b2),p2))
md.to_csv("/app/analysis/depmap/rnai_abl1.csv",index=False)
