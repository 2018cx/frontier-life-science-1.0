import pandas as pd,numpy as np
m=pd.read_csv('/app/data/geo/GSE255460_metadata.csv.gz')
with open('/app/analysis/out/sc_markers_255460.txt') as f:
 hdr=f.readline().strip().split('\t'); rows={}
 for l in f:
  p=l.strip().split('\t'); rows[p[0]]=np.array([int(x) for x in p[1:]])
hdr2=[x[:-2]+'-'+x[-1] for x in hdr]
mm=m.set_index('X').reindex(hdr2)
valid=mm.nCount_RNA.notna().values
for g,v in rows.items(): rows[g]=v[valid]
mm=mm[valid].copy()
print('rows',rows.keys())
# normalize each by total nCount
for g,v in rows.items():
 mm[g+'_log']=np.log1p(v/mm.nCount_RNA*1e4)
print(mm.groupby('celltype')[[g+'_log' for g in rows]].mean().round(2).to_string())
print('\nSpearman CTSS vs markers all cells')
from scipy import stats
for g in rows:
 if g!='CTSS':
  s=stats.spearmanr(mm.CTSS_log,mm[g+'_log']);print(g,round(s.statistic,3),f'p={s.pvalue:.3g}')
