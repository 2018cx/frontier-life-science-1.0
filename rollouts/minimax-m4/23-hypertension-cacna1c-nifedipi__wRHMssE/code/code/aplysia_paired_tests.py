#!/usr/bin/env python3
import pandas as pd,numpy as np
from scipy import stats
c=pd.read_csv('/app/analysis/results/aplysia_ltype_cell_means.tsv',sep='\t')
rows=[]
for metric in ['peak','end_step','step_auc','late_auc']:
 for cond in ['10nM','100nM','1uM','10uM','25uM']:
  g=c[c.condition==cond].dropna(subset=['control_'+metric])
  if len(g)>1: t,p=stats.ttest_rel(g[metric],g['control_'+metric])
  else: t,p=np.nan,np.nan
  rows.append({'metric':metric,'condition':cond,'n_cells':len(g),'mean_fraction_control':g['fraction_'+metric].mean(),'paired_t':t,'paired_p':p})
x=pd.DataFrame(rows); print(x.to_string(index=False)); x.to_csv('/app/analysis/results/aplysia_ltype_paired_tests.tsv',sep='\t',index=False)
