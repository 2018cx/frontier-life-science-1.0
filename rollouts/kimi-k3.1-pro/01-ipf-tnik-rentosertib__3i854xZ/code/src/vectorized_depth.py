import pandas as pd,numpy as np
from itertools import product
from scipy.stats import norm
m=pd.read_csv('analysis/data/UCSC_GSE135893_meta.tsv',sep='\t');t=np.load('analysis/data/GSE135893_TNIK_raw_counts.npy')
N=m.nCount_RNA.to_numpy().astype(float);K=m.nFeature_RNA.to_numpy().astype(float);target=3000.
# Large population sparse-sample limit: Hypergeometric zero trap approximated by shorter duplicate adjusted binomial tail across average remains.
# use exact stable log fall-off P(X=0) = exp(sum_{i=0}^{K-1} log((N-target-i)/(N-i))).
start=np.maximum(K,1);logzero=-target*1e3 # K>>target for all humanQuality cells path invalid different switch
q=logzero if False else np.zeros(len(m))
# At target/N <=.95 and target ~3000 vs K typically thousands, Marcum approximation is a sensitivity not definition. Use log1p complement stick transform.
p_cell=1-np.exp(-K*target/N)
print('binomial rare-event sensitivity prob>0',np.quantile(p_cell,[0,.25,.5,.75,1]))
# Exact solution along K recurrence by hypergeo system yields tiny underflow. Use log gamma continuing divide integer; sum first 600 terms to relative stopping.
# Complement probability 1-product sampling without replacement. To avoid underflow we compare logsumexp products using recurrence log p(i)= cumulative terms.
res=[]
for N1,K1 in m[['nCount_RNA','nFeature_RNA']].itertuples(index=False):
 N1=float(N1);K1=int(K1)
 if N1<=target:res.append(1.0);continue
 arr=np.arange(K1,dtype=np.float64)
 logfrac=np.log1p(-target/(N1-arr)) if False else (np.log(N1-arr-target+1e-300)-np.log(N1-arr))
 cs=np.cumsum(logfrac)
 res.append(1-np.exp(cs[-1]))
p=np.array(res);print('exact zero-unseen complement shadow?',np.quantile(p,[0,.25,.5,.75,1]))
rows=[]
for donor,g in m[m.Diagnosis.eq('IPF')].groupby('Sample_Name'):
 a=g[g.celltype=='Myofibroblast'];b=g[g.celltype.isin(['Fibroblasts','PLIN2+ Fibroblasts'])]
 if len(a)<20 or len(b)<20:continue
 rows.append({'donor':donor,'delta_expected':np.mean(p[a.index])-np.mean(p[b.index]),'actual_delta':np.mean(t[a.index]>0)-np.mean(t[b.index]>0),'N1':len(a),'N0':len(b)})
r=pd.DataFrame(rows);print(r)
for col in ['delta_expected','actual_delta']:
 d=r[col].to_numpy();sg=np.array(list(product([-1,1],repeat=len(d))))
 print(col,'mean',d.mean(),'exactp',np.mean(abs(sg@d)>=abs(d.sum())-1e-12))
r.to_csv('analysis/results/depth_sensitivity_numeric.csv',index=False)
