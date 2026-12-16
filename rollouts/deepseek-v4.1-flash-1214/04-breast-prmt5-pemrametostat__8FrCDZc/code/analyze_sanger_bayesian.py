import pandas as pd,numpy as np,re
from scipy.stats import mannwhitneyu,spearmanr
p='/app/analysis/downloads/project_score_bayesian.tsv'
with open(p) as f:
 names=f.readline().rstrip('\n').split('\t');ids=f.readline().rstrip('\n').split('\t')
 for line in f:
  z=line.rstrip('\n').split('\t')
  if z[1]=='PRMT5':break
row=pd.DataFrame({'model_name_hdr':names[3:],'model_id':ids[3:],'sanger_prmt5':pd.to_numeric(z[3:],errors='coerce')})
# duplicate screen columns are expected; aggregate within model
row=row.groupby('model_id',as_index=False).sanger_prmt5.median()
d=pd.read_csv('/app/analysis/breast_dependency_table.csv',usecols=['model_id','model_name','ESR1','PGR','ER','rb_loss','depmap_prmt5']).drop_duplicates('model_id')
d=d.merge(row,on='model_id',how='inner')
print('breast scored',len(d),'ER',d.ER.sum(),'RB loss',d.rb_loss.sum(),'both',(d.ER&d.rb_loss).sum())
print(d[['model_name','ESR1','PGR','ER','rb_loss','sanger_prmt5','depmap_prmt5']].sort_values(['rb_loss','ER','ESR1'],ascending=[False,False,False]).to_string(index=False,float_format=lambda x:f'{x:.2f}'))
print('\nSanger group medians')
print(d.groupby(['ER','rb_loss']).sanger_prmt5.agg(['count','median','mean','min','max']).to_string())
print('\ncorrelation ESR1 vs Sanger score',spearmanr(d.ESR1,d.sanger_prmt5,nan_policy='omit'))
d=d[d.ESR1.notna()].copy()
for th in [0.5,1,2,5,10]:
 er=d.ESR1>=th;a=d.loc[er,'sanger_prmt5'];b=d.loc[~er,'sanger_prmt5']
 print('cutoff',th,'n',len(a),len(b),'medians',round(a.median(),2),round(b.median(),2),'MWp',round(mannwhitneyu(a,b).pvalue,3))
# raw counts MCF7 percentile and Sanger continuous are independent assays/screens, correlation by line
print('\nDepMap-vs-Sanger line correlation',d[['depmap_prmt5','sanger_prmt5']].corr(method='spearman'))
d.to_csv('/app/analysis/sanger_dependency_table.csv',index=False)
