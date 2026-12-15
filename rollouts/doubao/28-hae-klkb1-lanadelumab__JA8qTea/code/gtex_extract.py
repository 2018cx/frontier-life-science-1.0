import pandas as pd
df=pd.read_csv("gtex_median_tpm.gct.gz",sep="\t",skiprows=2)
tissues=[c for c in df.columns if c not in ("Name","Description")]
genes=["KLKB1","F12","KNG1","SERPING1","PLG","F2","F11","BDKRB2"]
rows=[]
for g in genes:
    sub=df[df.Description==g]
    if sub.empty: print(g,"not found"); continue
    r=sub.iloc[0][tissues].astype(float)
    top=r.sort_values(ascending=False).head(4)
    liver=r["Liver"]
    rank=(r>liver).sum()+1
    rows.append((g,round(liver,3),rank,[(t,round(v,3)) for t,v in top.items()]))
for g,liv,rank,top in rows:
    print(f"{g:9} liver TPM={liv:8.3f} liver rank={rank:2d}/54  top4={top}")
