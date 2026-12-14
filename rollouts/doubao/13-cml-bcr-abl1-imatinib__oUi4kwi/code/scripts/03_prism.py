"""PRISM 24Q2: does imatinib selectively kill BCR-ABL1-fused models? Controls built in."""
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
D="/app/analysis/data/depmap"
fus=pd.read_csv(f"{D}/OmicsFusionFiltered.csv")
model=pd.read_csv(f"{D}/Model.csv").set_index("ModelID")
fused=set(fus[fus.FusionName.isin(["BCR--ABL1","ABL1--BCR"])].ModelID)
mat=pd.read_csv(f"{D}/PRISM_Data_Matrix.csv",index_col=0)
mat.index=[x.replace("BRD:","") for x in mat.index]
ima=mat.loc["BRD-K92723993-001-17-4"].dropna()
ima06=mat.loc["BRD-K92723993-001-06-7"].dropna()
lab=model[["CellLineName","OncotreeLineage","OncotreeSubtype"]]
df=pd.DataFrame({"lfc":ima}).join(lab,how="inner")
df["fused"]=df.index.isin(fused)
print("lines with imatinib LFC:",len(df),"| fused among them:",df.fused.sum())
def cliffs(a,b):
    a=np.asarray(a); b=np.asarray(b)
    gt=sum((x>b).sum() for x in a); lt=sum((x<b).sum() for x in a)
    return (gt-lt)/(len(a)*len(b))
f=df[df.fused].lfc; nf=df[~df.fused].lfc
u=mannwhitneyu(f,nf,alternative="two-sided")
print(f"\nALL LINEAGES: fused n={len(f)} median LFC={f.median():.3f} | non-fused n={len(nf)} median={nf.median():.3f}")
print(f"Mann-Whitney U p={u.pvalue:.2e} | Cliff's delta={cliffs(f,nf):.3f} (negative => fused more killed)")
mye=df[df.OncotreeLineage=="Myeloid"]
fm=mye[mye.fused].lfc; nm=mye[~mye.fused].lfc
um=mannwhitneyu(fm,nm,alternative="two-sided")
print(f"\nMYELOID ONLY: fused n={len(fm)} median={fm.median():.3f} | non-fused n={len(nm)} median={nm.median():.3f} | p={um.pvalue:.2e} | delta={cliffs(fm,nm):.3f}")
print("\nfused-line details:")
print(df[df.fused].sort_values("lfc")[["CellLineName","OncotreeSubtype","lfc"]].to_string())
# replication across the two batches
common=ima.index.intersection(ima06.index)
from scipy.stats import spearmanr
print("\nbatch replication Spearman:",round(spearmanr(ima[common],ima06[common]).statistic,3),"n=",len(common))
# all-drug control: rank every compound by fusion selectivity (Mann-Whitney z, signed toward fused killing)
res=[]
common_lines=mat.columns.intersection(df.index)
fus_cols=[c for c in common_lines if c in fused]
oth_cols=[c for c in common_lines if c not in fused]
for drug,row in mat[common_lines].dropna(how="all").iterrows():
    a=row[fus_cols].dropna(); b=row[oth_cols].dropna()
    if len(a)>=10 and len(b)>=100:
        z=mannwhitneyu(a,b,alternative="two-sided").statistic
        # standardized effect
        n1,n2=len(a),len(b); mu=n1*n2/2; sd=np.sqrt(n1*n2*(n1+n2+1)/12)
        res.append((drug,(z-mu)/sd, a.median()-b.median()))
rr=pd.DataFrame(res,columns=["broad_id","mw_z","median_diff"]).sort_values("mw_z")
rr["rank"]=range(1,len(rr)+1)
print("\nall-drug fusion-selectivity ranking (most negative z = most selectively kills fused lines):")
print("total drugs ranked:",len(rr))
print(rr[rr.broad_id.str.contains("K92723993")].to_string(index=False))
print("\n10 most fusion-selective drugs overall:")
print(rr.head(10).to_string(index=False))
df.to_csv("/app/analysis/output/prism_imatinib_perline.csv")
rr.to_csv("/app/analysis/output/prism_drug_ranking.csv",index=False)
