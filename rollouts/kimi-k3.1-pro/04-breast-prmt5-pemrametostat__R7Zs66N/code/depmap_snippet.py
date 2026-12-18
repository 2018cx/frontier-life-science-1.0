import pandas as pd,numpy as np
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
from pathlib import Path
mutids=set(pd.read_csv('/app/analysis/rb1_breast_variants_selected.csv',usecols=['ModelID']).ModelID) if Path('/app/analysis/rb1_breast_variants_selected.csv').exists() else set()
d=pd.read_csv('/app/analysis/breast_measurements.csv',index_col=0)
print('SHAPE',d.shape,'COLS',list(d.columns))
e=pd.read_csv('/app/analysis/breast_effects_covariates.csv',index_col=0)
d=d.join(e,rsuffix='_e')
print(d[['CellLineName','LegacySubSubtype','ESR1 (2099)','RB1 (5925)','RB1 (5925)_cn','PRMT5 (10419)','PRMT5 (10419)_cn']].sort_values('RB1 (5925)_cn').to_string(index=False))
for strata in ['ALL','ER_META','ER_RNA']:
 x=d[d['PRMT5 (10419)'].notna()]
 if strata=='ER_META':x=x[x.LegacySubSubtype.str.startswith('ERpos',na=False)]
 if strata=='ER_RNA':x=x[x['ESR1 (2099)']>1]
 print(strata,'N',len(x),'PRMT5mean',x['PRMT5 (10419)'].mean(),'median',x['PRMT5 (10419)'].median())
 for cutoff in [.01,.1,.25,.35,.5]:
  z=x[x['RB1 (5925)_cn']<cutoff];w=x[x['RB1 (5925)_cn']>=cutoff]
  if len(z)>0:print('CUTOFF',cutoff,'DepletedNames',z.CellLineName.tolist(),'n_loss',len(z),'PRMT5meanLoss',z['PRMT5 (10419)'].mean(),'intact',w['PRMT5 (10419)'].mean(),'max_p',mannwhitneyu(z['PRMT5 (10419)'],w['PRMT5 (10419)']).pvalue if len(z)*len(w)>0 else None)
full=pd.read_pickle('/app/analysis/breast_gene_effects.pkl')
for lab,sel in [('ALL',d['PRMT5 (10419)'].notna()),('ER_META',d.LegacySubSubtype.str.startswith('ERpos',na=False)&d['PRMT5 (10419)'].notna()),('ER_RNA',(d['ESR1 (2099)']>1)&d['PRMT5 (10419)'].notna())]:
 x=full.loc[d.index[sel][d.index[sel].intersection(full.index)]];med=x.median();rank=med.rank();print('RANK',lab,'LINES',len(x),'MEDIAN',med['PRMT5 (10419)'],'RANK_OF18443',rank['PRMT5 (10419)'],'PCTL',rank['PRMT5 (10419)']/18443)
