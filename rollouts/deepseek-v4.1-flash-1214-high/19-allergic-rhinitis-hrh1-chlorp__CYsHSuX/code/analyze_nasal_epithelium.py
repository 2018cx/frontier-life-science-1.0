import h5py, pandas as pd, numpy as np
p='/app/analysis/data/nasal_epithelium_cellxgene.h5ad'
f=h5py.File(p,'r')
raw=f['raw/X']; names=np.array([x.decode() if isinstance(x,bytes) else x for x in f['raw/var/features'][:]])
def col(k):
 z=f['obs'][k]
 if isinstance(z,h5py.Group): return np.array([x.decode() if isinstance(x,bytes) else x for x in z['categories'][:]],dtype=object)[z['codes'][:]]
 return z[:]
obs=pd.DataFrame({k:col(k) for k in ['cell_type','donor_id','sample_id','nCount_RNA']})
obs.index=obs.index.astype(str)
indptr=raw['indptr'][:]; inds=raw['indices'][:]; data=raw['data'][:]
libs=obs.nCount_RNA.values.astype(float)
rows=[]
for g in ['HRH1','HRH2','HRH3','HRH4']:
 gi=np.where(names==g)[0]
 if not len(gi): continue
 gi=int(gi[0]); x=np.zeros(len(obs),dtype=float)
 pos=np.flatnonzero(inds==gi); x[np.searchsorted(indptr,pos,side='right')-1]=data[pos]
 z=obs.copy();z['count']=x;z['cpt10k']=1e4*x/np.maximum(libs,1)
 for ct,w in z.groupby('cell_type'):
  rows.append({'gene':g,'cell_type':ct,'n':len(w),'detected':int((w['count']>0).sum()),'detection':float((w['count']>0).mean()),'mean_count':float(w['count'].mean()),'mean_cpt10k':float(w['cpt10k'].mean())})
R=pd.DataFrame(rows);R.to_csv('/app/analysis/nasal_epithelium_histamine_receptors.csv',index=False)
print('shape',raw.attrs['shape'],'nnz',len(data),'raw library vs obs corr',np.corrcoef(np.add.reduceat(data,indptr[:-1]),libs)[0,1])
print(R[R.gene=='HRH1'].sort_values(['detection','mean_cpt10k'],ascending=False).to_string(index=False))
