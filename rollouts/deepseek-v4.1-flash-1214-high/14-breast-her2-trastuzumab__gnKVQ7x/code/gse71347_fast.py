import glob,os,numpy as np,pandas as pd,rdata
from parse_cel import parse
from scipy import stats
# metadata
meta={}
for block in open('/app/data/GSE71347_samples.txt').read().split('^SAMPLE = ')[1:]:
 gsm=block.splitlines()[0]; title=[l.split(' = ',1)[1] for l in block.splitlines() if l.startswith('!Sample_title = ')][0]; meta[gsm]=title
arrs={}
for gsm in meta:
 fs=glob.glob(f'/app/data/geo/71347_cel/{gsm}_*.CEL.gz')
 if fs: arrs[gsm]=parse(fs[0])[2][0]
print('arrays',len(arrs))
# map cdf xy -> various indexing
cdf=rdata.read_rda('/tmp/hgu133plus2cdf/data/hgu133plus2cdf.rda')['hgu133plus2cdf']
def get_vals(arr,xy,mode):
 x=xy[:,0].astype(int); y=xy[:,1].astype(int)
 if mode=='rowmajor_xy': idx=np.clip(x,0,1163)*1164+np.clip(y,0,1163)
 elif mode=='rowmajor_yx': idx=np.clip(y,0,1163)*1164+np.clip(x,0,1163)
 elif mode=='colmajor_xy': idx=np.clip(x,0,1163)*1164+np.clip(y,0,1163)
 return np.median(arr[idx])
# 24h controls/KD
sel=[g for g in arrs if '24 hrs' in meta[g]]
for probe in ['210930_s_at','216836_s_at']:
 print('\nprobe',probe,'xy minmax',cdf[probe].values.min(0),cdf[probe].values.max(0))
 for mode in ['rowmajor_xy','rowmajor_yx']:
  vals={g:get_vals(arrs[g],cdf[probe].values,mode) for g in sel}
  C=np.log2([vals[g] for g in sel if 'Control siRNA' in meta[g]]); K=np.log2([vals[g] for g in sel if 'HER2 siRNA' in meta[g]])
  print(mode,'Ctrl',C.mean(),C,'KD',K.mean(),K,'FC',K.mean()-C.mean(),'t',stats.ttest_ind(K,C,equal_var=False))
# compute all ERBB2 probes and common marker probes
profiles=[]
for mode in ['rowmajor_xy','rowmajor_yx']:
 P={}
 for g in sel:
  vals=[]
  for p in cdf.keys():
   try: vals.append(get_vals(arrs[g],cdf[p].values,mode))
   except: vals.append(np.nan)
  P[g]=np.log2(np.array(vals))
 print('\nmode',mode,'shape',len(P[sel[0]]))
 # group effect across top variable probes: use 2000 highest variance
 X=np.array([P[g] for g in sel]); V=np.nanvar(X,axis=0); ii=np.argsort(V)[-2000:]
 si=[i for i,g in enumerate(sel) if 'HER2 siRNA' in meta[g]]; ci=[i for i,g in enumerate(sel) if 'Control siRNA' in meta[g]]
 d=X[si][:,ii].mean(0)-X[ci][:,ii].mean(0)
 probes=list(cdf.keys()); probes=[p for p in probes]
 # map ERBB2 probe effects
 for p in ['210930_s_at','216836_s_at']:
  j=probes.index(p); print('log2FC',p, X[si,j].mean()-X[ci,j].mean(),'ctrl',X[ci,j].mean(),'kd',X[si,j].mean())
 print('variable probe log2FC median',np.median(d),'values quantiles',np.quantile(d,[.05,.25,.5,.75,.95]))
 # sample PCA
 from sklearn.decomposition import PCA
 Z=(X[:,ii]-np.nanmean(X[:,ii],0))/np.nanstd(X[:,ii],0); pc=PCA(2).fit(Z); print('PCA',pc.explained_variance_ratio_); print(pd.DataFrame(pc.transform(Z),index=sel,columns=['PC1','PC2']).to_string())
