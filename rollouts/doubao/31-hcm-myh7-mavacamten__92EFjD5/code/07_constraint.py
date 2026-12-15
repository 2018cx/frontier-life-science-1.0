import pandas as pd, numpy as np
df=pd.read_csv("/app/data/gnomad/gnomad.v4.1.constraint_metrics.tsv",sep="\t",dtype={"canonical":str,"mane_select":str})
print("rows:",len(df),"| genes:",df.gene.nunique())
can=df[df.canonical.str.lower()=="true"].copy()
print("canonical rows:",len(can))
genes=["MYH7","MYBPC3","TNNT2","TNNI3","TPM1","ACTC1","MYL2","MYL3"]
cols=["gene","transcript","lof.obs","lof.exp","lof.oe","lof.oe_ci.upper","lof.pLI","lof.z_score",
      "mis.obs","mis.exp","mis.oe","mis.z_score","mis_pphen.oe"]
sub=can[can.gene.isin(genes)][cols]
print(sub.to_string(index=False))
for metric in ["lof.pLI","lof.oe_ci.upper","mis.z_score","mis.oe","lof.z_score"]:
    vals=pd.to_numeric(can[metric],errors="coerce").dropna()
    v=float(can.loc[can.gene=="MYH7",metric].iloc[0])
    print(f"MYH7 {metric}={v:.4g} percentile={100*(vals<=v).mean():.1f} (n={len(vals)})")
pli=pd.to_numeric(can["lof.pLI"],errors="coerce")
print("genes pLI>=0.9:",int((pli>=0.9).sum()),"of",int(pli.notna().sum()))
sub.to_csv("/app/data/gnomad/constraint_genes.csv",index=False)
