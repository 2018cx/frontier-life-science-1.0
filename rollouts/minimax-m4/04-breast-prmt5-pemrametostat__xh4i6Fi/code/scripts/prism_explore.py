import numpy as np,pandas as pd
from scipy import stats
allm=pd.read_pickle('/app/analysis/results/depmap_master.pkl')
pr=pd.read_csv('/app/data/prism/Extended_Primary_Data_Matrix.csv',index_col=0)
ids={'pemrametostat':'BRD:BRD-K00003421-001-01-9','EPZ015666':'BRD:BRD-K70446295-001-01-7'}
drug=pr.loc[list(ids.values())].T.rename(columns=dict(zip(ids.values(),ids.keys())))
z=allm.merge(drug,left_on='ModelID',right_index=True,how='left')
for d in ids:
 y=z[['PRMT5_gene_effect',d]].dropna()
 print(d,'n',len(y),'pearson',stats.pearsonr(y.PRMT5_gene_effect,y[d]),'spearman',stats.spearmanr(y.PRMT5_gene_effect,y[d]))
# drug-drug
q=z[['pemrametostat','EPZ015666']].dropna();print('drug-drug n',len(q),'pearson',stats.pearsonr(q.pemrametostat,q.EPZ015666),'spearman',stats.spearmanr(q.pemrametostat,q.EPZ015666))
# distributions
for d in ids:
 print(d,z[d].describe().to_string())
# RB groups
for scope,df in [('pan',z),('breast',z[z.is_cancer_breast])]:
 for d in ids:
  for col in ['RB1_strict_genetic','RB1_cn1_or_lof','RB1_expr_low']:
   a=df[df[col]][d].dropna();c=df[~df[col]][d].dropna()
   if len(a) and len(c): print(scope,d,col,'def',len(a),a.mean(),a.median(),'other',len(c),c.mean(),c.median(),'MWU',stats.mannwhitneyu(a,c))
# breast ER labels
b=z[z.is_cancer_breast]
print('\nbreast drug by ER label')
print(b.groupby('ER_label')[['pemrametostat','EPZ015666']].agg(['count','mean','median']).to_string())
# correlations in breast
for d in ids:
 y=b[['PRMT5_gene_effect',d]].dropna();print('breast',d,len(y),stats.spearmanr(y.PRMT5_gene_effect,y[d]))
# save
z.to_pickle('/app/analysis/results/depmap_prism_master.pkl')
