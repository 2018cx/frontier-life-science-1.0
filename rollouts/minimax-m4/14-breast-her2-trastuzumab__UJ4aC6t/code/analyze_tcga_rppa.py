import pandas as pd,numpy as np
from scipy import stats
r=pd.read_csv('gdc_brca_rppa_selected.tsv',sep='\t')
num=['AKT','AKT_pS473','EGFR','EGFR_pY1068','HER2','HER2_pY1248','PTEN','RB_pS807S811','S6_pS235S236']
for c in num: r[c]=pd.to_numeric(r[c],errors='coerce')
r=r.groupby(['case_id','submitter_id'],as_index=False).agg({c:'mean' for c in num}|{'file_id':'nunique'})
tc=pd.read_csv('tcga_brca_erbb2_case_level.tsv',sep='\t')
d=tc.merge(r,on=['case_id','submitter_id'],how='inner')
print('merged',len(d),'rppa cases',len(r),'tcga',len(tc))
for c in ['HER2','HER2_pY1248','AKT_pS473','S6_pS235S236']:
 print('\n',c,'summary',d[c].describe().to_string())
 for x in ['erbb2_seg_mean','log2_tpm1']:
  print(x,'spearman',stats.spearmanr(d[x],d[c],nan_policy='omit'),'pearson',stats.pearsonr(d[x],d[c]))
for th in [0.5,1.0,1.5,2.0]:
 g=d.erbb2_seg_mean>=th
 print('\nthreshold',th,'n',int(g.sum()))
 for c in ['HER2','HER2_pY1248','AKT_pS473','S6_pS235S236']:
  x=d.loc[g,c].dropna(); y=d.loc[~g,c].dropna(); print(c,'high med',x.median(),'low med',y.median(),'MWU',stats.mannwhitneyu(x,y))
d.to_csv('tcga_brca_erbb2_rppa_merged.tsv',sep='\t',index=False)
