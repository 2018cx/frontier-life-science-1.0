from common import *
import numpy as np,pandas as pd,h5py
from scipy.sparse import csr_matrix
genes='ATP4A ATP4B HRH2 CCKBR CHRM3 KCNQ1 KCNE2 SLC26A7 SLC4A2 CLIC6 CA2 ATP1A1 ATP1B1 ATP12A ATP6V1A MUC5AC MUC6 PGC GAST TFF1 EPCAM HDC'.split()
def column(k):
 if isinstance(k,h5py.Dataset):return k.asstr()[:] if k.dtype.kind=='O' else k[:]
 return k['categories'].asstr()[:][k['codes'][:]]
def make(prefix):
 fn=next(raw.glob(prefix+'*.h5ad'));out=tab/(prefix+'.csv.gz')
 if out.exists(): return pd.read_csv(out)
 f=h5py.File(fn,'r');a=f['raw/X'];x=csr_matrix((a['data'][:],a['indices'][:],a['indptr'][:]),shape=a.attrs['shape']);assert np.all(x.data>=0) and np.all(x.data==np.floor(x.data));v=column(f['raw/var/feature_name']);sel=[g for g in genes if g in v];print(fn.name,x.shape,'missing',set(genes)-set(sel));ix=[int(np.flatnonzero(v==g).item()) for g in sel];df=pd.DataFrame(x[:,ix].toarray().astype('int32'),columns=sel);df['depth']=np.asarray(x.sum(1)).ravel().astype(int)
 for field in ['disease','donor_id','cell_type','assay','sample_category','study','donorID_unified','donor_disease','is_primary_data']:
  if field in f['obs']: df[field]=column(f['obs/'+field])
 df.to_csv(out,index=False);return df
if __name__=='__main__':
 for prefix in ('0d3807','9ba037'):
  df=make(prefix);print(df.groupby(['disease','cell_type']).size().unstack(0).fillna(0).astype(int));print(df[df.cell_type=='parietal cell'].groupby(['donor_id']+([x for x in ['donorID_unified','study','sample_category','donor_disease','disease'] if x in df])).size());print(df.groupby('cell_type')[['ATP4A','ATP4B','CLIC6','KCNQ1','HRH2']].sum())
