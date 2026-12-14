#!/usr/bin/env python3
"""Functional engagement: BMS-986202 (deucravacitinib-class JH2 TYK2i, in-vivo
tool analog) vs vehicle (GSE262211), and Tyk2-KO genetic dependency (GSE146102/103)."""
import gzip, json, os
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

GEO="/app/analysis/data/geo"; OUT="/app/analysis/results"
MISG=["Ifit1","Ifit2","Ifit3","Isg15","Mx1","Mx2","Oas1a","Oas2","Oas3","Oasl1","Oasl2",
      "Ifi27","Ifi44","Ifi44l","Stat1","Irf7","Irf9","Ifitm1","Ifitm3","Bst2","Rsad2",
      "Usp18","Xaf1","Trim25","Gbp2","Gbp2b","Isg20","Plscr1","Eif2ak2","Cxcl10"]
JAKM=["Tyk2","Jak1","Ifnar1","Ifnar2","Stat2","Tardbp","Rigi","Ifih1","Mavs","Ifnb1"]
ensm=json.load(open(f"{GEO}/ensg_mouse.json"))
ID2SYM={v:k for k,v in ensm.items()}

def readgz(p):
    with gzip.open(p,"rt") as f: head=f.readline()
    sep="\t" if head.count("\t")>=head.count(",") else ","
    return pd.read_csv(p, sep=sep, index_col=0)

def isg_score(df, panel):
    avail=[g for g in panel if g in df.index]
    z=df.loc[avail].sub(df.loc[avail].mean(axis=1),axis=0).div(
        df.loc[avail].std(axis=1,ddof=0).replace(0,np.nan),axis=0)
    return z.mean(axis=0), avail

def mw(a,b):
    u,p=stats.mannwhitneyu(a,b,alternative="two-sided")
    return p, 2*u/(len(a)*len(b))-1

# ---------------- GSE262211 NOD: BMS-986202 vs vehicle ----------------
df=readgz(f"{GEO}/GSE262211_NOD_q3.txt.gz")
print("GSE262211 NOD q3 matrix:", df.shape)
smap=pd.read_csv(f"{OUT}/GSE262211_sample_map.csv")
smap["dcc_col"]=smap["dsp"].astype(str)+".dcc"
meta=smap[smap.dcc_col.isin(df.columns)].copy()
print("mapped samples:", len(meta), "of", df.shape[1])
meta["drug"]=np.where(meta.treatment.str.contains("BMS"),"BMS986202","vehicle")
sc,avail=isg_score(df, MISG)
meta["ISG_score"]=meta.dcc_col.map(sc)
rows=[]
for (strain,tissue),grp in meta.groupby(["strain","tissue"]):
    v=grp[grp.drug=="vehicle"]["ISG_score"].dropna()
    b=grp[grp.drug=="BMS986202"]["ISG_score"].dropna()
    if len(v)>=3 and len(b)>=3:
        p,rb=mw(b,v); tt=stats.ttest_ind(b,v,equal_var=False).pvalue
        rows.append(dict(strain=strain,tissue=tissue,n_vehicle=len(v),n_BMS=len(b),
            mean_vehicle=v.mean(),mean_BMS=b.mean(),delta=b.mean()-v.mean(),
            mw_p=p,rank_biserial=rb,welch_p=tt))
r=pd.DataFrame(rows).sort_values("mw_p")
print("\nISG score, BMS-986202 vs vehicle:")
print(r.to_string(index=False, float_format=lambda x:f"{x:.4g}"))
r.to_csv(f"{OUT}/GSE262211_BMS_ISG.csv", index=False)
# gene-level per tissue (rank-based)
gene_tabs=[]
for (strain,tissue),grp in meta.groupby(["strain","tissue"]):
    cv=grp[grp.drug=="vehicle"].dcc_col; cb=grp[grp.drug=="BMS986202"].dcc_col
    for g in MISG+JAKM:
        if g not in df.index: continue
        a=df.loc[g,cb].astype(float); b=df.loc[g,cv].astype(float)
        pv,rb=mw(a,b)
        gene_tabs.append(dict(strain=strain,tissue=tissue,gene=g,
            delta_BMS_minus_vehicle=a.mean()-b.mean(),mw_p=pv,rank_biserial=rb))
gdf=pd.DataFrame(gene_tabs)
gdf["fdr_bh"]=gdf.groupby(["strain","tissue"])["mw_p"].transform(lambda p: multipletests(p,method="fdr_bh")[1])
gdf.to_csv(f"{OUT}/GSE262211_gene_level.csv", index=False)
print("\nNOD pancreas gene-level (15 strongest):")
print(gdf[(gdf.strain=="NOD/ShiLT")].sort_values("mw_p").head(15).to_string(index=False, float_format=lambda x:f"{x:.4g}"))

# ---------------- GSE146102 / 146103: WT vs Tyk2 KO ----------------
for tag,fname,outn in [("AEC","GSE146102_AEC.txt.gz","GSE146102"),("NPh","GSE146103_NPh.txt.gz","GSE146103")]:
    raw=readgz(f"{GEO}/{fname}")
    raw=raw.rename(index=ID2SYM)
    raw=raw.groupby(raw.index).sum()
    print("\n"+"="*20, fname, raw.shape)
    cromap=pd.read_csv(f"{GEO}/{outn}_cro_map.csv")
    def grp(cond):
        tl=cond.lower(); geno="KO" if "ko" in tl else "WT"
        if "mock" in tl: stim="mock"
        elif "ifnl" in tl: stim="IFNL"
        elif "ifn" in tl: stim="IFNa"
        else: stim="?"
        return pd.Series([geno,stim])
    cromap[["geno","stim"]]=cromap["condition"].apply(lambda c: grp(str(c)))
    meta2=cromap.set_index("cro").reindex(raw.columns)
    meta2.index.name="sample"
    print(meta2.groupby(["geno","stim"]).size())
    sc2,av2=isg_score(raw, MISG)
    meta2["ISG_score"]=meta2.index.map(sc2)
    summ=[]
    for stim in ["IFNa","IFNL"]:
        wt=meta2[(meta2.geno=="WT")&(meta2.stim==stim)]["ISG_score"]
        ko=meta2[(meta2.geno=="KO")&(meta2.stim==stim)]["ISG_score"]
        pv,rb=mw(ko,wt)
        summ.append(dict(stim=stim,WT_mean=wt.mean(),KO_mean=ko.mean(),KO_minus_WT=ko.mean()-wt.mean(),
                         mw_p=pv,rank_biserial=rb,n_WT=len(wt),n_KO=len(ko)))
    s=pd.DataFrame(summ); print(s.to_string(index=False, float_format=lambda x:f"{x:.4g}"))
    s.to_csv(f"{OUT}/{outn}_KO_ISG.csv", index=False)
    # mock baseline + IFIT/STAT gene table for IFNa
    gg=[]
    for g in MISG+JAKM:
        if g not in raw.index: continue
        wt=meta2[(meta2.geno=="WT")&(meta2.stim=="IFNa")].index
        ko=meta2[(meta2.geno=="KO")&(meta2.stim=="IFNa")].index
        pv,rb=mw(raw.loc[g,ko],raw.loc[g,wt])
        gg.append(dict(gene=g,delta_KO_minus_WT=raw.loc[g,ko].mean()-raw.loc[g,wt].mean(),mw_p=pv,rb=rb))
    gg=pd.DataFrame(gg).sort_values("mw_p"); gg["fdr_bh"]=multipletests(gg.mw_p,method="fdr_bh")[1]
    gg.to_csv(f"{OUT}/{outn}_KO_genes.csv", index=False)
    print(gg.head(12).to_string(index=False, float_format=lambda x:f"{x:.4g}"))

# ---------------- GSE262211 LCMV (acute viral model): BMS-986202 vs vehicle ----------------
dl=readgz(f"{GEO}/GSE262211_LCMV_q3.txt.gz")
print("\n"+"="*20,"GSE262211 LCMV q3", dl.shape)
ml=smap[smap.dcc_col.isin(dl.columns)].copy()
ml["drug"]=np.where(ml.treatment.str.contains("BMS"),"BMS986202","vehicle")
scl,_=isg_score(dl, MISG)
ml["ISG_score"]=ml.dcc_col.map(scl)
rows=[]
for (tissue,day),grp in ml.groupby(["tissue","day"]):
    v=grp[grp.drug=="vehicle"]["ISG_score"].dropna(); b=grp[grp.drug=="BMS986202"]["ISG_score"].dropna()
    if len(v)>=3 and len(b)>=3:
        p,rb=mw(b,v); tt=stats.ttest_ind(b,v,equal_var=False).pvalue
        rows.append(dict(tissue=tissue,day=day,n_vehicle=len(v),n_BMS=len(b),
            mean_vehicle=v.mean(),mean_BMS=b.mean(),delta=b.mean()-v.mean(),mw_p=p,rb=rb,welch_p=tt))
rl=pd.DataFrame(rows).sort_values("mw_p")
print(rl.to_string(index=False, float_format=lambda x:f"{x:.4g}"))
rl.to_csv(f"{OUT}/GSE262211_LCMV_BMS_ISG.csv", index=False)

print("\nDONE")
