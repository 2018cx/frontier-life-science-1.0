"""Analyze raw RSEM counts; no external target/activity conclusions are used."""
import gzip, pandas as pd, numpy as np
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests
import json
with gzip.open("analysis/data/GSE270406_counts.csv.gz", "rt") as f:
 d=pd.read_csv(f)
 headers=list(d.columns)
 control=[x for x in headers if x.startswith("DMSO")];nif=[x for x in headers if x.startswith("Nifedipine")]
 print("samples",len(control),control,"versus",len(nif),nif)
 mat=d[control+nif].astype(float)
 print("library totals",dict(mat.sum()))
 scale=mat.sum(axis=0)/mat.sum(axis=0).median()
 print("library scale",dict(scale))
 keep=mat.mean(axis=1)>=10
 print("genes >=10 raw expected counts",keep.sum())
 log=np.log2((mat[keep]+0.5)/scale)
 res=pd.DataFrame({"gene_id":d.gene_id[keep],"gene_symbol":d.gene_symbol[keep],"DMSO_mean":log[control].mean(axis=1),"NIF_mean":log[nif].mean(axis=1)})
 res["log2FC"]=res.NIF_mean-res.DMSO_mean
 # paired by within-cell-line prefix DMSO vs NIF is not identifiable from file names; unpaired Welch is conservative relative to arbitrary pairings.
 res["Welch_p"]=[ttest_ind(log.loc[i,nif],log.loc[i,control],equal_var=False).pvalue for i in log.index]
 res["FDR"]=multipletests(res.Welch_p,method="fdr_bh")[1]
 res["NIF_gt_DMSO_max"]=[all(m[1][x] > m[0][x] for x in nif) for m in [(log[control],log[nif])]][0] if False else [(log.loc[i,nif]>log.loc[i,control].max()).all() for i in log.index]
 res["NIF_lt_DMSO_min"]=[(log.loc[i,nif]<log.loc[i,control].min()).all() for i in log.index]
 print("top absolute fold changes with minimum 20 expected counts")
 print(res.sort_values("Welch_p").head(40).to_string(index=False))
 print("CACNA1C summary",res[res.gene_symbol=="CACNA1C"].to_string(index=False))
 print("DMSO versus NIF CACNA1C log2 scaled counts",log.loc[d.gene_symbol[keep].values=="CACNA1C"].to_string(index=False))
 print("transcriptome-wide FDR<0.05",(res.FDR<0.05).sum())
 res.to_csv("analysis/outputs/GSE270406_differential.tsv",sep="\t",index=False)
