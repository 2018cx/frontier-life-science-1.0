import pandas as pd,numpy as np
h=pd.read_csv('/app/analysis/tables/hdx_long.tsv',sep='\t');h=h[h.conf.isin(['High','Medium'])]
key=['variant','state','start','end','sequence','charge','time'];p=h.pivot_table(index=key,columns='replicate',values='D').dropna()
print('paired rows',len(p),'corr',p[1].corr(p[2]),'median abs diff',np.median(np.abs(p[1]-p[2])),'mean abs diff',np.mean(np.abs(p[1]-p[2])))
for v,g in p.groupby(level=0): print(v,len(g),g[1].corr(g[2]),np.median(np.abs(g[1]-g[2])))
