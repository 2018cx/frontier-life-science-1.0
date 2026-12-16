import pandas as pd,numpy as np,json,re,resource,gc
print('start',flush=True)
samples=json.load(open('/app/data/raw/geo/GSE294021_samples.json')); meta=[]
for s in samples:
 title=s['!Sample_title'][0]; desc=s.get('!Sample_description',[]); lib=[d for d in desc if not d.startswith('Library name:')][-1]
 m=re.match(r'(hiPSC-CMs|HUVEC ECs|hiPSC-FBs) day (\d+) incubation (.*?) rep (\d+)',title)
 if m: meta.append({'gsm':s['gsm'],'library':lib,'cell':m.group(1),'treatment':m.group(3).replace(' TTR Fibrils','').replace('TTR Fibrils','').strip()})
meta=pd.DataFrame(meta); print(meta.shape,flush=True)
cnt=pd.read_csv('/app/data/raw/geo/GSE294021_Raw_counts.tsv.gz',sep='\t',index_col=0); print('cnt',cnt.shape,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
X=cnt[meta.library.tolist()].T; print('X',X.shape,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
X=X.loc[:,X.sum(axis=0)>0]; print('filter',X.shape,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
pos=(X>0).all(axis=0); print('pos',pos.sum(),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
loggeo=np.log(X.loc[:,pos]).mean(axis=0); print('loggeo',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
size=np.exp(loggeo-np.median(loggeo)); size=size/np.exp(np.mean(np.log(size))); print(size.head(),flush=True)
norm=X.div(size,axis=0); print('norm',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
log=np.log2(norm+1); print('log',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
from sklearn.decomposition import PCA
pca=PCA(n_components=3,svd_solver='randomized',random_state=0); pcs=pca.fit_transform(log.T); print('pca',pcs.shape,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
