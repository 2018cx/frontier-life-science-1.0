import gzip,numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
p='/app/analysis/data/GSE63142_mat.gz'
with gzip.open(p,'rt',errors='replace') as f:lines=f.readlines()
labels=[]
for l in lines:
 if l.startswith('!Sample_characteristics_ch1') and 'individual:' in l:labels=[x.strip('"').replace('individual: ','') for x in l.rstrip('\n').split('\t')[1:]]
header=[x.strip('"') for x in next(l for l in lines if l.startswith('"ID_REF"')).rstrip('\n').split('\t')[1:]]
d={};inside=False
probes={'A_23_P502464','A_23_P111321','A_23_P70849','A_23_P213706','A_23_P251031','A_23_P51217','A_24_P245379','A_24_P347411'}
for l in lines:
 if l.startswith('"ID_REF"'):inside=True;continue
 if l.startswith('!series_matrix_table_end'):break
 if inside:
  v=l.rstrip('\n').split('\t');pid=v[0].strip('"')
  if pid in probes:d[pid]=np.array([float(x) for x in v[1:]])
labels=np.array(labels); x=d['A_23_P502464']
for name,pid in [('ARG1','A_23_P111321'),('NOS3','A_23_P70849'),('IL13','A_23_P251031'),('CLCA1','A_23_P51217'),('SERPINB2','A_24_P245379'),('POSTN','A_24_P347411')]:
 for grp in ['all','asthma','control']:
  m=np.ones(len(labels),dtype=bool) if grp=='all' else (labels!='control') if grp=='asthma' else (labels=='control')
  r=stats.spearmanr(x[m],d[pid][m]);pr=stats.pearsonr(x[m],d[pid][m]);print(name,grp,'n',m.sum(),'spearman',r.statistic,'p',r.pvalue,'pearson',pr.statistic,'p',pr.pvalue)
