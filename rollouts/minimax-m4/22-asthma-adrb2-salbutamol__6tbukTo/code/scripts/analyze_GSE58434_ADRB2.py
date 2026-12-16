#!/usr/bin/env python3
import json,pandas as pd,numpy as np
from scipy import stats
from scipy.stats import binomtest
p='analysis/raw/GSE58434_All_Sample_FPKM_Matrix.txt.gz';d=pd.read_csv(p,sep='\t');m=pd.DataFrame(json.load(open('analysis/results/GSE58434_sample_metadata.json')))
for key in ['disease','treatment','donor']:
 m[key]=m.characteristics.apply(lambda x: next((v.split(': ',1)[1] for v in x if v.startswith(key+': ')),None))
m=m[m.title.isin(d.columns)];x=d[d.gene_short_name=='ADRB2'].iloc[0]
all_rows=[]
for tr in ['Albuterol','Vitamin-D']:
 rows=[]
 for donor,g in m.groupby('donor'):
  b=g[g.treatment=='Baseline'].title;a=g[g.treatment==tr].title
  if len(b)==len(a)==1:
   rows.append({'donor':donor,'disease':g.disease.iloc[0],'treatment':tr,'baseline_FPKM':x[b.iloc[0]],'treated_FPKM':x[a.iloc[0]],'log2FC':np.log2(x[a.iloc[0]]+.1)-np.log2(x[b.iloc[0]]+.1)})
 r=pd.DataFrame(rows);all_rows.append(r)
 print(tr,'n',len(r),'mean_log2FC',r.log2FC.mean(),'paired_p',stats.ttest_1samp(r.log2FC,0).pvalue,'negative',int((r.log2FC<0).sum()),'sign_p',binomtest((r.log2FC<0).sum(),len(r),.5).pvalue)
 for dis,g in r.groupby('disease'): print(' ',dis,'n',len(g),'mean',g.log2FC.mean(),'p',stats.ttest_1samp(g.log2FC,0).pvalue)
pd.concat(all_rows).to_csv('analysis/results/GSE58434_ADRB2_paired_values.csv',index=False)
