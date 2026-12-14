import pandas as pd, numpy as np
df=pd.read_csv("data/geo/GSE197962_sgRNA_counts.txt.gz",sep="\t")
print(df.shape, df.columns.tolist())
counts=[c for c in df.columns if c not in ("sgRNA","Gene")]
# CPM normalization
cp=df[counts].div(df[counts].sum(axis=0),axis=1)*1e6
log=np.log2(cp+0.5)
conds={"WT":["WT"],"Alpha":["Alpha_1","Alpha_2"],"Beta":["Beta_1","Beta_2"]}
ctrl_uninf=["Uninfected_1","Uninfected_2"]; ctrl_input=["Input_1","Input_2"]
def gene_score(sel, ctrl):
    lfc=log[sel].mean(axis=1)-log[ctrl].mean(axis=1)
    g=pd.DataFrame({"gene":df["Gene"],"lfc":lfc})
    # robust gene score = mean of guide LFCs (Brunello has 4 guides/gene)
    agg=g.groupby("gene")["lfc"].agg(["mean","median","max","count"])
    # genome-wide z using median/MAD
    med=agg["mean"].median(); mad=(agg["mean"]-med).abs().median()*1.4826
    agg["z"]=(agg["mean"]-med)/mad
    agg["rank"]=agg["z"].rank(ascending=False).astype(int)
    agg["n"]=len(agg); agg["rank_pct"]=(100*agg["rank"]/len(agg)).round(1)
    return agg.sort_values("z",ascending=False)
keys=["AAK1","GAK","BMP2K","STK16","ACE2","CTSL","CTSB","NPC1","VPS35","SNX27","AP2M1","CLTC"]
summary={}
for cond,sel in conds.items():
    for cname,ctrl in [("vsUninfected",ctrl_uninf),("vsInput",ctrl_input)]:
        agg=gene_score(sel,ctrl)
        agg.to_csv(f"results/gse197962_{cond}_{cname}.tsv",sep="\t")
        summary[(cond,cname)]=agg
        print(f"\n== {cond} {cname}: top10 = {list(agg.head(10).index)}")
        sub=agg.loc[[g for g in keys if g in agg.index],["z","rank","rank_pct","mean"]]
        print(sub.round(3).to_string())
# combined table for AAK1 across all six analyses
rows=[]
for (cond,cname),agg in summary.items():
    r=agg.loc["AAK1"]
    rows.append([cond,cname,round(r["z"],3),int(r["rank"]),int(r["n"]),r["rank_pct"],round(r["mean"],3)])
out=pd.DataFrame(rows,columns=["condition","control","AAK1_z","AAK1_rank","n_genes","rank_pct","mean_guide_lfc"])
out.to_csv("results/gse197962_aak1.tsv",sep="\t",index=False)
print("\n",out.to_string(index=False))
