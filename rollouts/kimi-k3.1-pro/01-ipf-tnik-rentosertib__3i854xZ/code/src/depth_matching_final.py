import pandas as pd,numpy as np
from itertools import product
m=pd.read_csv('analysis/data/UCSC_GSE135893_meta.tsv',sep='\t')
t=np.load('analysis/data/GSE135893_TNIK_raw_counts.npy')
target=3000
p=[]
for N,K in zip(m.nCount_RNA,m.nFeature_RNA):
 N=int(N);K=int(K)
 if N<=target:p.append(1.0);continue
 q=1e-290
 for i in range(max(0,target-K)):
  logterm=np.log(N-i-1)-np.log(N-i)
  q=q*np.exp(logterm) if q>0 else np.exp(logterm)
 p.append(max(0.,min(1.,1-q)))
p=np.array(p);print('downsample probability',np.quantile(p,[0,.25,.5,.75,1]))
rows=[]
for donor,g in m[m.Diagnosis.eq('IPF')].groupby('Sample_Name'):
 a=g[g.celltype=='Myofibroblast'];b=g[g.celltype.isin(['Fibroblasts','PLIN2+ Fibroblasts'])]
 if len(a)<20 or len(b)<20:continue
 delta=np.mean(p[a.index])-np.mean(p[b.index]);actual=np.mean(t[a.index]>0)-np.mean(t[b.index]>0)
 rows.append(['x'+donor,delta,actual,len(a),len(b)])
r=pd.DataFrame(rows,columns=['donor','depth_null_delta','observed_delta','n1','n0'])
sg=np.array(list(product([-1,1],repeat=len(r))))
for col in ['depth_null_delta','observed_delta']:
 d=r[col].to_numpy();print(col,'exactp',np.mean(abs(sg@d)>=abs(d.sum())-1e-12),'mean',d.mean())
print(r.to_string(index=False))
r.to_csv('analysis/results/depth_null_state.csv',index=False)
# Add hypergeom density not overflow at large N and K with scipy. Column p is irreducible from reported nCount_RNA and positive counts.
