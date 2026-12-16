import pandas as pd,numpy as np
from scipy import stats
seg=pd.read_csv('/app/analysis/tcga_meso_segment_metrics_file.csv')
expr=pd.read_csv('/app/analysis/tcga_meso_expression.csv')
wide=expr.pivot(index='case',columns='gene',values='log2_tpm1').reset_index()
for metric in ['weighted_abs','frac_abs_ge_0_2','n_abs_ge_0_2','n_segments']:
 print('\n',metric)
 for i,sub in seg.groupby('file_id'):
  pass
 # file-level merge; each case has 2 files; label replicate by order
 seg2=seg.copy(); seg2['rep']=seg2.groupby('case').cumcount()
 for rep in [0,1]:
  d=seg2[seg2.rep==rep].merge(wide[['case','BUB1']],on='case')
  print('rep',rep,'n',len(d),'pearson',stats.pearsonr(d.BUB1,d[metric]),'spearman',stats.spearmanr(d.BUB1,d[metric]))
