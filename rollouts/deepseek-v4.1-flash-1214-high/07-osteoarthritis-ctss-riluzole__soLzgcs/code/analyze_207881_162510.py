import pandas as pd,gzip,numpy as np
from scipy import stats
from pathlib import Path
D=Path('/app/data/geo');O=Path('/app/analysis/out')
genes=['CTSS','CTSB','CTSD','CTSK','LGMN','ACP5','MMP13','MMP3','ADAMTS4','ADAMTS5','COL2A1','ACAN','SOX9','PRG4','COMP','COL1A1','COL10A1','RUNX2','IL1B','IL6','PTGS2','NOS2','GPX4']
# GSE162510 rat IL1B human? chondrocytes 60 libs; values counts (10 donors x 6 treatments). investigate labels
x=pd.read_csv(D/'GSE162510_RawCounts_Star_20180227.txt.gz',sep='\t',index_col=0)
print('GSE162510',x.shape,list(x.columns)[:20],list(x.columns)[-10:])
x['mean']=x.mean(1);x['nz']=(x>0).sum(1)
print('CTSS row\n',x.loc[[g for g in genes if g in x.index],['mean','nz']].sort_values('mean',ascending=False).head(20).to_string())
# group 1-6 replicate treatments, test each treatment vs control 1
r=[]
for g in genes:
 if g in x.index:
  vals=x.loc[g].drop(['mean','nz'])
  for k in range(2,7):
   a=vals[[c for c in x.columns if c.startswith('CR') and c.endswith(f'-{k}')]].astype(float)
   c=vals[[c for c in x.columns if c.startswith('CR') and c.endswith('-1')]].astype(float)
   r.append([g,k,c.mean(),a.mean(),stats.mannwhitneyu(a,c).pvalue])
print('\nGSE162510 treatment contrasts\n',pd.DataFrame(r,columns=['gene','treatment','control_mean','trt_mean','MWU_p']).query("gene in ['CTSS','MMP13','COL2A1','ACAN','GPX4','NOS2','PTGS2']").to_string(index=False))
# GSE207881 60 human chondrocyte libraries. count from header 60
z=pd.read_csv(D/'GSE207881_processed_data-revised.txt.gz',sep='\t',index_col=0)
print('\nGSE207881',z.shape,'CTSS row mean',z.loc['CTSS'].mean() if 'CTSS' in z.index else 'missing','min/max',z.loc['CTSS'].min(),z.loc['CTSS'].max())
# sample names encode donor/treatment? print
print(list(z.columns)[:15])
# correlation CTSS and library mean (normalization sanity), genes
cs=z.loc['CTSS']
for g in genes:
 if g in z.index and g!='CTSS':
  s=stats.spearmanr(cs,z.loc[g]);print(g,round(s.statistic,3),f'p={s.pvalue:.3g}')
