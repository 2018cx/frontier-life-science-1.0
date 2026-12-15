import pandas as pd, gzip, json
v4=pd.read_csv("gnomad_v41.tsv",sep="\t",low_memory=False)
genes=["KLKB1","SERPING1","F12","PLG","KNG1","ANGPT1","MYOF","HS3ST6",
       "F2","F9","F10","F11","F5","F7","SERPINC1","PROC","PROS1"]
cols=["gene","transcript","canonical","mane_select","lof.obs","lof.exp","lof.oe",
      "lof.oe_ci.lower","lof.oe_ci.upper","lof.pLI","lof.z_score","mis.oe"]
sub=v4[v4.gene.isin(genes)].copy()
# one row per gene: prefer mane_select then canonical
sub["rank"]=sub["mane_select"].fillna(False).astype(int)+sub["canonical"].fillna(False).astype(int)
sub=sub.sort_values("rank",ascending=False).drop_duplicates("gene")
sub=sub.set_index("gene").reindex(genes)
out=sub[cols[3:]].reset_index()
print(out.to_string(index=False))
out.to_csv("gnomad_v41_extract.tsv",sep="\t",index=False)
# v2.1.1
with gzip.open("gnomad_v211.bgz","rt") as f:
    v2=pd.read_csv(f,sep="\t",low_memory=False)
print("\nv2.1.1 columns sample:",[c for c in v2.columns if 'pLI' in c or 'oe' in c or c=='gene'][:10])
v2s=v2[v2.gene.isin(genes)][["gene","pLI","oe_lof","oe_lof_lower","oe_lof_upper","obs_lof","exp_lof"]]
print(v2s.to_string(index=False))
v2s.to_csv("gnomad_v211_extract.tsv",sep="\t",index=False)
