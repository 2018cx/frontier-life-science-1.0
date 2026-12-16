import pandas as pd, numpy as np
df=pd.read_excel("/app/analysis/kinome/kinome/../davis2011_MOESM5.xls") if False else pd.read_excel("/app/analysis/kinome/davis2011_MOESM5.xls")
meta_cols=["Accession Number","Entrez Gene Symbol","Kinase"]
compounds=[c for c in df.columns if c not in meta_cols]
print("n kinases",len(df),"n compounds",len(compounds))
im=df[["Entrez Gene Symbol","Kinase","Imatinib"]].copy()
im["Kd_nM"]=pd.to_numeric(im["Imatinib"],errors="coerce")
print("\n=== Imatinib: kinases with Kd < 3 uM (n=%d) ==="%(im["Kd_nM"]<3000).sum())
s=im[im["Kd_nM"]<3000].sort_values("Kd_nM")
print(s.to_string(index=False))
print("\n=== ABL1 / ABL2 entries ===")
print(im[im["Entrez Gene Symbol"].isin(["ABL1","ABL2"])].to_string(index=False))
meas=im["Kd_nM"].dropna()
print("\nmeasured entries: %d / %d ; missing: %d"%(len(meas),len(im),im["Kd_nM"].isna().sum()))
for thr in [10,100,1000,3000,10000,30000,100000]:
    print("  Kd < %7d nM : %3d kinases (%.1f%% of measured)"%(thr,(meas<thr).sum(),100*(meas<thr).mean()))
print("\nmedian Kd of measured panel: %.1f nM ; max: %.1f nM"%(meas.median(),meas.max()))
abl1_np=im.loc[im["Kinase"]=="ABL1-nonphosphorylated","Kd_nM"].iloc[0]
print("\nABL1-nonphosphorylated Kd = %s nM ; rank among measured = %d (1 = tightest)"%(abl1_np,int((meas<abl1_np).sum())+1))
# all ABL family + imatinib targets
for k in ["ABL1-nonphosphorylated","ABL1-phosphorylated","ABL1(T315I)-nonphosphorylated","ABL1(T315I)-phosphorylated","ABL2","KIT","PDGFRA","PDGFRB","CSF1R","DDR1","DDR2","RET","FLT3","SRC","LCK","SYK","MAPK14","NTRK1","EGFR","ERBB2","FGFR1","VEGFR2","BRAF","CDK2","CDK9","JAK2","MET","AURKA","PLK1"]:
    r=im[im["Kinase"]==k]
    if len(r): print("  %-32s %s nM"%(k, r["Kd_nM"].iloc[0] if not pd.isna(r["Kd_nM"].iloc[0]) else "not measured (>max)"))
    else:
        r2=im[im["Entrez Gene Symbol"]==k]
        if len(r2): print("  %-32s %s nM (by gene symbol)"%(k, r2["Kd_nM"].iloc[0] if not pd.isna(r2["Kd_nM"].iloc[0]) else "not measured"))
        else: print("  %-32s not in panel"%k)
im.to_csv("/app/analysis/kinome/imatinib_kd_442kinases.csv",index=False)
