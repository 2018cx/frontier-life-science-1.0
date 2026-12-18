import pandas as pd,numpy as np
from statsmodels.formula.api import ols
from scipy import stats
p=pd.read_pickle('/app/analysis/breast_gene_effects.pkl');print('FULL',p.shape)
d=pd.read_csv('/app/analysis/breast_model_table.csv',index_col=0);print('DMODEL',d.shape)
for gt in ['PRMT5 (10419)','WEE1 (7465)','PRMT1 (3276)','PRMT6 (55170)','RB1 (5925)']:
 for lab,g in [('breast',d),('er',d[d.er_meta]),('er_or_rna',d[d.er_meta|d.er_loose])]:
  print(gt,lab,g[gt].describe().round(4).to_dict())
print('CURRENT_RB_CONDITION',d[d.rb_deletion_035][['CellLineName','er_meta','er_loose','PRMT5 (10419)']].to_string())
# Explicit contrast missing states rather than missing-as-intact.
for x in d.columns:
 if x.endswith(('_cn','_rna','_abs')):print('MISSING',x,int(d[x].isna().sum()))
for target in ['PRMT5 (10419)','WEE1 (7465)']:
 g=d[(d['RB1 (5925)_cn'].notna())&(d[target].notna())&(d.er_meta)].copy()
 res=ols(f'Q("{target}") ~ rb_deletion_035',data=g).fit(cov_type='HC3');print(target,'erbunch n',len(g),'deficient',g.rb_deletion_035.sum(),res.pvalues.to_dict())
