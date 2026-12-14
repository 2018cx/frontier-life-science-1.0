import pandas as pd, glob, os, numpy as np
rows=[]
genes=["AAK1","GAK","BMP2K","STK16","ACE2","CTSL","CTSB","AP2M1","CLTC","PIK3C3","NPC1","VPS35","SNX27"]
files=sorted(f for f in glob.glob("data/geo/gse175666/*.xlsx") if "Supplementary_Data_2" not in f)
for f in files:
    screen=os.path.basename(f).replace("GSE175666_","").replace(".xlsx","").replace("Supplementary_Data_","Supp")
    xl=pd.ExcelFile(f)
    zsheet=[s for s in xl.sheet_names if "zscore" in s][0]
    df=pd.read_excel(f, sheet_name=zsheet)
    df=df.rename(columns={df.columns[0]:"gene",df.columns[1]:"z",df.columns[2]:"rank"})
    df["gene"]=df["gene"].astype(str).str.upper()
    n=len(df)
    for g in genes:
        hit=df[df.gene==g]
        if len(hit):
            h=hit.iloc[0]
            rows.append([screen,g,round(float(h.z),3),int(h["rank"]),n,round(100*int(h["rank"])/n,2)])
res=pd.DataFrame(rows,columns=["screen","gene","z","rank","n_genes","rank_pct"])
res.to_csv("results/crispr_meta_lookup.tsv",sep="\t",index=False)
pd.set_option("display.width",250)
print(res.pivot(index="screen",columns="gene",values="z").round(2).to_string())
print()
print("=== AAK1 per screen (KO: positive z = proviral dependency; Act: negative z = activation restricts) ===")
print(res[res.gene=="AAK1"].to_string(index=False))
