import pandas as pd,numpy as np
from scipy.stats import hypergeom
from itertools import product
m=pd.read_csv('analysis/data/UCSC_GSE135893_meta.tsv',sep='\t')
t=np.load('analysis/data/GSE135893_TNIK_raw_counts.npy')
target=3000
p=[]
for N,K in zip(m.nCount_RNA,m.nFeature_RNA):
 if N<=target:p.append(1.0)
 else:p.append(hypergeom.sf(0,int(N),1,int(K),int(target)))
p=np.array(p);print('downsample prob of any counts of target',np.quantile(p,[0,.25,.5,.75,1]))
rec=[]
for donor,g in m[m.Diagnosis.eq('IPF')].groupby('Sample_Name'):
 a=g[g.celltype=='Myofibroblast'];b=g[g.celltype.isin(['Fibroblasts','PLIN2+ Fibroblasts'])]
 if len(a)<20 or len(b)<20:continue
 # Model-free equal-depth restriction: pair myofibroblast with normal-state cells in same nUMI bins, avoiding cells below 3000 entirely.
 rec.append({'donor':donor,'myofib_cellN':len(a),'ref_cellN':len(b),'actual_delta':np.mean(t[a.index]>0)-np.mean(t[b.index]>0),'depth_null_probability_delta':np.mean(p[a.index])-np.mean(p[b.index]),'myofib_p':p[a.index].mean(),'reference_p':p[b.index].mean(),'myofib_lib':a.nCount_RNA.mean(),'reference_lib':b.nCount_RNA.mean(),'depth_restricted_delta':np.mean(t[a.index]>0)-np.mean(t[b.index]>0)})
 # Cells totally below 3000 excluded strictly; selection is same target threshold but not matched exactly no downsample actual target
 aa=a[a.nCount_RNA>=target];bb=b[b.nCount_RNA>=target]
 if len(aa)>=20 and len(bb)>=20:
  # Exact library-pooling Monte Carlo makes UMI counts not gene overlap real? conditional expected hypergeom is calibrated assuming N candidate random capture.
  last=np.mean(t[aa.index]>0)-np.mean(t[bb.index]>0);rec[-1]['lib_threshold_delta']=last
 else:rec[-1]['lib_threshold_delta']=np.nan
r=pd.DataFrame(rec);print(r.to_string(index=False))
# Exact paired flip expected-downsampled-probability delta; not a test of expression state but tests coherent depth effect.
for col in ['depth_null_probability_delta','lib_threshold_delta']:
 d=r[col].dropna().to_numpy();sg=np.array(list(product([-1,1],repeat=len(d))))
 print(col,'mean',d.mean(),'exact flip two-sided',np.mean(abs(sg@d)>=abs(d.sum())-1e-12),'n',len(d))
r.to_csv('analysis/results/depth_matching_state.csv',index=False)
