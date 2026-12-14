#!/usr/bin/env python3
"""
Independent TDP-43 perturbation evidence (public GEO raw counts):
 GSE126542 - human FTD/ALS frontal cortex NeuN+ nuclei, 7 subjects x
             TDP-43 retained (TN, positive) vs TDP-43 lost (TP, negative): paired.
 GSE162644 - SH-SY5Y neuroblastoma, control (n=2) vs TDP-43 knockdown (n=2).
Question: does loss of TDP-43 activate the type-I interferon / TYK2 axis?
"""
import gzip, json
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

GEO="/app/analysis/data/geo"
OUT="/app/analysis/results"
ISG=["IFIT1","IFIT2","IFIT3","ISG15","MX1","MX2","OAS1","OAS2","OAS3","OASL","IFI6","IFI27",
"IFI44","IFI44L","STAT1","IRF7","IRF9","IFITM1","IFITM3","BST2","RSAD2","USP18","HERC5","XAF1",
"TRIM22","GBP1","GBP2","ISG20","PLSCR1","EIF2AK2","CXCL10"]
EXTRA=["TYK2","JAK1","IFNAR1","IFNAR2","STAT2","TARDBP","DDX58","IFIH1","MAVS","IFNB1"]
ensg=json.load(open(f"{GEO}/ensg_map.json"))

def cpm(df):
    lib=df.sum(axis=0)
    return df.div(lib,axis=1)*1e6

# ---------- GSE126542: paired human nuclei ----------
cnt=pd.read_csv(f"{GEO}/GSE126542_counts.txt.gz", sep="\t", index_col=0)
log=np.log2(cpm(cnt)+0.5)
subjects=sorted({c.split("_")[0] for c in log.columns})
tn=[f"{s}_TN" for s in subjects]; tp=[f"{s}_TP" for s in subjects]
rows=[]
for g in ISG+EXTRA:
    if g not in log.index: continue
    d=(log.loc[g,tp].values - log.loc[g,tn].values)
    tt=stats.ttest_rel(log.loc[g,tp], log.loc[g,tn]).pvalue
    try: wp=stats.wilcoxon(log.loc[g,tp], log.loc[g,tn]).pvalue
    except ValueError: wp=np.nan
    rows.append(dict(gene=g, mean_log2FC_TPminusTN=d.mean(), median_log2FC=np.median(d),
                     n_positive=int((d>0).sum()), n_pairs=len(d), paired_t_p=tt, wilcoxon_p=wp))
r1=pd.DataFrame(rows)
r1["fdr_bh"]=multipletests(r1["paired_t_p"].fillna(1), method="fdr_bh")[1]
r1=r1.sort_values("paired_t_p")
r1.to_csv(f"{OUT}/GSE126542_paired_TDP43loss.csv", index=False)
# ISG score per sample: mean z across ISGs (z across samples per gene)
sub=log.loc[[g for g in ISG if g in log.index]]
z=sub.sub(sub.mean(axis=1),axis=0).div(sub.std(axis=1,ddof=0).replace(0,np.nan),axis=0)
score=z.mean(axis=0)
sc=pd.DataFrame({"sample":score.index,"ISG_score":score.values,
                 "group":["TDP_loss" if c.endswith("TP") else "TDP_retained" for c in score.index],
                 "subject":[c.split("_")[0] for c in score.index]})
sc.to_csv(f"{OUT}/GSE126542_ISG_scores.csv", index=False)
dscore=sc[sc.group=="TDP_loss"]["ISG_score"].values - sc[sc.group=="TDP_retained"]["ISG_score"].values
print("="*20,"GSE126542 paired neuronal nuclei (n=7 subjects)")
print("TARDBP log2FC TP-TN:", r1[r1.gene=="TARDBP"][["mean_log2FC_TPminusTN","paired_t_p"]].values)
print("ISG score: retained mean %.3f, loss mean %.3f, paired diff %.3f, paired-t p=%.4g, n+ =%d/7"%(
    sc[sc.group=="TDP_retained"].ISG_score.mean(), sc[sc.group=="TDP_loss"].ISG_score.mean(),
    dscore.mean(), stats.ttest_rel(sc[sc.group=="TDP_loss"].ISG_score, sc[sc.group=="TDP_retained"].ISG_score).pvalue,
    (dscore>0).sum()))
print(r1.head(16).to_string(index=False, float_format=lambda x:f"{x:.4g}"))

# ---------- GSE162644: TDP-43 KD in SH-SY5Y ----------
raw=pd.read_csv(f"{GEO}/GSE162644_counts.csv.gz", index_col=0)
raw.index=[i.split(".")[0] for i in raw.index]
inv={v:k for k,v in ensg.items()}
raw=raw.groupby(raw.index).sum()
named=raw.rename(index=lambda i: inv.get(i,i))
named=named.groupby(named.index).sum()
log2=np.log2(cpm(named)+0.5)
ctrl=["4901-WD-1","4901-WD-2"]; kd=["4901-WD-3","4901-WD-4"]
rows=[]
for g in ISG+EXTRA:
    if g not in log2.index: continue
    fc=log2.loc[g,kd].mean()-log2.loc[g,ctrl].mean()
    rows.append(dict(gene=g, log2FC_KDminusCtrl=fc,
                     ctrl_mean_logCPM=log2.loc[g,ctrl].mean(), kd_mean_logCPM=log2.loc[g,kd].mean()))
r2=pd.DataFrame(rows).sort_values("log2FC_KDminusCtrl", ascending=False)
r2.to_csv(f"{OUT}/GSE162644_TDP43_KD.csv", index=False)
sub2=log2.loc[[g for g in ISG if g in log2.index]]
z2=sub2.sub(sub2.mean(axis=1),axis=0).div(sub2.std(axis=1,ddof=0).replace(0,np.nan),axis=0)
print("\n"+"="*20,"GSE162644 SH-SY5Y TDP-43 knockdown (n=2/group, descriptive only)")
print("TARDBP log2FC KD-ctrl: %.3f"% r2[r2.gene=="TARDBP"].log2FC_KDminusCtrl.iloc[0])
print("ISG score ctrl %.3f vs KD %.3f (diff %+.3f)"%(
  z2[ctrl].mean().mean(), z2[kd].mean().mean(), z2[kd].mean().mean()-z2[ctrl].mean().mean()))
print(r2.head(18).to_string(index=False, float_format=lambda x:f"{x:.3f}"))
print("\nsaved CSVs to", OUT)
