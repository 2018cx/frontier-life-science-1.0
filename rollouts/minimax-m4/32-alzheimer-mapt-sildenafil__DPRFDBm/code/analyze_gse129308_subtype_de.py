import os,glob
import numpy as np,pandas as pd,h5py
from scipy import sparse,stats
from geo_extract import clean
from geo_meta import sample_table
D='/app/data/raw/GSE129308'; OUT='/app/analysis/tables'
meta=clean(sample_table('/app/data/raw/GSE129308_series_matrix.txt.gz'))
meta['file']=meta['gsm'].map(lambda x: glob.glob(f'{D}/{x}_*.h5')[0])
meta['donor']=meta['title'].str.extract(r'^(\d+)-')[0]
meta['sort']=meta['title'].str.extract(r'-(MAP2|AT8|NeuN|All_Nuclei)')[0]
meta['is_primary']=~meta['title'].str.startswith('6b-')
meta['group']=np.where(meta['disease'].str.contains('Alzheimer'),'AD',np.where(meta['disease'].str.contains('Healthy'),'Control','other'))
exc=['SLC17A7','CAMK2A','SATB2','RORB','CUX2','TBR1']; inh=['GAD1','GAD2','SLC6A1','VIP','PVALB','SST','LAMP5']; markers=exc+inh
info=[]; rows=[]; names0=None
for _,m in meta.iterrows():
 with h5py.File(m['file'],'r') as f:
  g=f['matrix']; X=sparse.csc_matrix((g['data'][:],g['indices'][:],g['indptr'][:]),shape=tuple(g['shape'][:])); names=g['features']['name'][:].astype(str)
  if names0 is None: names0=names
  idx={n:i for i,n in enumerate(names)}; tot=np.asarray(X.sum(axis=0)).ravel().astype(float); scale=1e4/np.maximum(tot,1)
  sub=X[[idx[x] for x in markers],:].T.toarray().astype(float)*scale[:,None]; l=np.log1p(sub)
  es=l[:,[markers.index(x) for x in exc]].mean(axis=1); ins=l[:,[markers.index(x) for x in inh]].mean(axis=1)
  cls=np.where(es-ins>0.15,'excitatory',np.where(ins-es>0.15,'inhibitory','ambiguous'))
  for c in ['excitatory','inhibitory','ambiguous']:
   sel=cls==c
   if sel.sum()==0: continue
   sums=np.asarray(X[:,sel].sum(axis=1)).ravel().astype(np.int64)
   info.append({'gsm':m['gsm'],'donor':m['donor'],'sort':m['sort'],'group':m['group'],'is_primary':m['is_primary'],'subtype':c,'n_cells':int(sel.sum()),'total_umi':int(sums.sum())})
   rows.append(sums)
info=pd.DataFrame(info); C=np.vstack(rows).T
lib=C.sum(axis=0); L=np.log2(C/lib*1e6+1)
for subtype in ['excitatory','inhibitory']:
 sel=info[(info.is_primary)&(info.group=='AD')&(info.sort.isin(['MAP2','AT8']))&(info.subtype==subtype)].copy()
 donors=sorted(sel.donor.unique()); A=[];B=[]
 for d in donors:
  a=sel[(sel.donor==d)&(sel.sort=='AT8')].index.tolist(); b=sel[(sel.donor==d)&(sel.sort=='MAP2')].index.tolist()
  if len(a)==1 and len(b)==1: A.append(a[0]); B.append(b[0])
 A=np.array(A);B=np.array(B); X=L[:,A];Y=L[:,B]; diff=X-Y
 n=diff.shape[1]; mean=diff.mean(axis=1); sd=diff.std(axis=1,ddof=1); t=np.divide(mean,sd/np.sqrt(n),out=np.zeros_like(mean),where=sd>0); p=2*stats.t.sf(np.abs(t),n-1)
 de=pd.DataFrame({'gene':names0,'n':n,'mean_diff':mean,'median_diff':np.median(diff,axis=1),'t':t,'p':p,'mean_AT8':X.mean(axis=1),'mean_MAP2':Y.mean(axis=1)}).sort_values('p')
 de.to_csv(f'{OUT}/GSE129308_{subtype}_paired_DE.tsv.gz',sep='\t',index=False,compression='gzip')
 print('\n',subtype,'genes tested',len(de),'n donors',n,'MAPT row')
 print(de[de.gene=='MAPT'].to_string(index=False))
 print('top 20'); print(de.head(20).to_string(index=False))
