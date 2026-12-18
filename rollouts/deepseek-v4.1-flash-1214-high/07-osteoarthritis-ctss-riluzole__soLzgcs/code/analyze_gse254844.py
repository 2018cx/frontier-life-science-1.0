import pandas as pd,gzip,numpy as np
from scipy import stats
from pathlib import Path
D=Path('/app/data/geo');O=Path('/app/analysis/out')
m=pd.read_csv(D/'GSE254844_Geoseq-metadata.csv.gz')

count=pd.read_csv(D/'GSE254844_processed_counts.txt.gz',sep=r'\s+',index_col=0)
# metadata rows match columns exactly: 124 x 124
print('shape',count.shape,m.shape)
# parse columns
cols=count.columns.tolist()
rows=[]
import re
for c in cols:
 mt=re.match(r'^(Control|NWB|WB)\.(AS|SZ|MZ|DZ)',c)
 grp,zone=mt.groups()
 rows.append([c,grp,zone])
md=pd.DataFrame(rows,columns=['col','group','zone'])
print(pd.crosstab(md.group,md.zone))
lib=count.sum(0); norm=np.log1p(count.div(lib,axis=1)*1e6)
genes=['CTSS','CTSB','CTSD','CTSK','LGMN','MMP13','MMP3','ADAMTS5','COL2A1','ACAN','SOX9','PRG4','COMP','COL1A1','COL10A1','RUNX2','IL1B','PTGS2','NOS2','CD68','PTPRC','GPX4']
print('\nSummary by group (mean log1p CPM):')
genes=[g for g in genes if g in norm.index]
z=norm.loc[genes].T.join(md.set_index('col'))
print(z.groupby('group')[genes].mean().round(2).to_string())
print('\nCTSS group comparisons:')
ct=z.CTSS
for a,b in [('NWB','Control'),('WB','Control'),('WB','NWB')]:
 x=ct[z.group==a];y=ct[z.group==b]
 print(a,'vs',b,'means',x.mean(),y.mean(),'median',x.median(),y.median(),'MWU p',stats.mannwhitneyu(x,y).pvalue)
print('\nCTSS by zone')
print(z.groupby('zone').CTSS.agg(['count','mean','median']).round(3))
print('\nSpearman across 124 bulk RNA-seq libraries (OA groups NWB+WB):')
oa=z[z.group!='Control']
for g in ['MMP13','MMP3','ADAMTS5','COL2A1','ACAN','SOX9','PRG4','COMP','COL1A1','COL10A1','RUNX2','IL1B','PTGS2','CD68','PTPRC']:
 if g in oa:
  s=stats.spearmanr(oa.CTSS,oa[g]); print(g,round(s.statistic,3),f'p={s.pvalue:.3g}')
# within-group correlations, adjust repeated donor impossible because column IDs pseudo-anonymized
