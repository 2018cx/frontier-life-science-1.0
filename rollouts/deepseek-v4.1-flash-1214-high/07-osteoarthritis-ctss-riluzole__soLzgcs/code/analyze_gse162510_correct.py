import pandas as pd,numpy as np
from scipy import stats
z=pd.read_csv('/app/data/geo/GSE162510_RawCounts_Star_20180227.txt.gz',sep='\t',index_col=0)
norm=np.log1p(z.div(z.sum(0),axis=1)*1e4)
pt=sorted(set(c.split('-')[0] for c in norm.columns))
genes=[g for g in ['CTSS','CTSB','CTSD','CTSK','LGMN','MMP13','MMP3','ADAMTS5','COL2A1','ACAN','SOX9','PRG4','COMP','COL1A1','COL10A1','IL1B','IL6','PTGS2','NOS2','GPX4','SLC7A11','AKT1'] if g in norm.index]
for name,a,b in [('IL1 - ctrl',4,1),('Ze10 - ctrl',2,1),('Ze20 - ctrl',3,1),('IL1+Ze10 - IL1',5,4),('IL1+Ze20 - IL1',6,4)]:
 rows=[]
 for g in genes:
  x=np.array([norm.loc[g,f'{p}-{a}'] for p in pt]);y=np.array([norm.loc[g,f'{p}-{b}'] for p in pt]);t,pv=stats.ttest_rel(x,y)
  rows.append([g,x.mean(),y.mean(),(x-y).mean(),pv])
 print('\n',name)
 print(pd.DataFrame(rows,columns=['gene','a_mean','b_mean','delta','paired_t_p']).to_string(index=False,float_format=lambda v:f'{v:.3g}'))
