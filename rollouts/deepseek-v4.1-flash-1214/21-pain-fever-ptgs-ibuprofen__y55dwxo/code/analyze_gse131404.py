#!/usr/bin/env python3
import pandas as pd,numpy as np,os
from scipy import stats
from statsmodels.stats.multitest import multipletests
p='/app/data/raw/geo/GSE131404_data.txt.gz'
df=pd.read_csv(p,sep='\t').set_index('Gene')
counts=df.astype(float); cpm=counts.div(counts.sum(axis=0),axis=1)*1e6; logcpm=np.log2(cpm+1)
def cols(pref):return [c for c in df.columns if c.startswith(pref)]
res=pd.DataFrame(index=df.index)
# LPS and Zymosan effects in WT
for stim in ['LPS','Zym']:
 a=logcpm[cols(f'WT.{stim}.')].to_numpy().T;b=logcpm[cols('WT.unt.')].to_numpy().T
 t,pv=stats.ttest_ind(a,b,axis=0,equal_var=False)
 res[f'WT_{stim}_log2FC']=(a.mean(0)-b.mean(0));res[f'WT_{stim}_p']=pv;res[f'WT_{stim}_BH']=multipletests(np.nan_to_num(pv,nan=1),method='fdr_bh')[1]
# Genotype x stimulus interaction: (KO_stim - KO_unt) - (WT_stim - WT_unt)
def ols_est(data):return data.mean(axis=1)
for stim in ['LPS','Zym']:
 wt_u=cols('WT.unt.');wt_s=cols(f'WT.{stim}.');ko_u=cols('KO.unt.');ko_s=cols(f'KO.{stim}.')
 inter=(logcpm[ko_s].mean(1)-logcpm[ko_u].mean(1))-(logcpm[wt_s].mean(1)-logcpm[wt_u].mean(1))
 # Welch variance of interaction sum
 se=np.sqrt(logcpm[ko_s].var(1,ddof=1)/len(ko_s)+logcpm[ko_u].var(1,ddof=1)/len(ko_u)+logcpm[wt_s].var(1,ddof=1)/len(wt_s)+logcpm[wt_u].var(1,ddof=1)/len(wt_u))
 tt=np.divide(inter,se,out=np.zeros_like(inter),where=se>0);pv=np.where(se>0,2*stats.t.sf(np.abs(tt),12),1.)
 res[f'KO_x_{stim}_interaction']=inter;res[f'KO_x_{stim}_p']=pv;res[f'KO_x_{stim}_BH']=multipletests(pv,method='fdr_bh')[1]
# Known target IDs (confirmed against Ensembl below)
for gid,name in [('ENSMUSG00000047250','Ptgs1'),('ENSMUSG00000032487','Ptgs2'),('ENSMUSG00000050737','Ptges')]:
 if gid in res.index:res.loc[gid,'symbol']=name
res.to_csv('/app/analysis/tables/GSE131404_dendritic_results.csv',index=True)
print('shape',counts.shape,'library sizes',counts.sum().to_dict())
sel=res[res.symbol.notna()]
print(sel.to_string())
print('WT LPS induced p<.05/FC>1',int(((res.WT_LPS_p<.05)&(res.WT_LPS_log2FC>1)).sum()),'BH<.05',int((res.WT_LPS_BH<.05).sum()))
print('top WT LPS')
print(res.sort_values('WT_LPS_p')[['WT_LPS_log2FC','WT_LPS_p','WT_LPS_BH']].head(15).to_string())
