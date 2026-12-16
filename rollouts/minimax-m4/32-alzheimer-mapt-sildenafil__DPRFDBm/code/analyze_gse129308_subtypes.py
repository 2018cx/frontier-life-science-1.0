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
exc=['SLC17A7','CAMK2A','SATB2','RORB','CUX2','TBR1']
inh=['GAD1','GAD2','SLC6A1','VIP','PVALB','SST','LAMP5']
markers=exc+inh+['MAPT']
res=[]; cellstats=[]
for _,m in meta.iterrows():
 with h5py.File(m['file'],'r') as f:
  g=f['matrix']; shape=tuple(g['shape'][:]); X=sparse.csc_matrix((g['data'][:],g['indices'][:],g['indptr'][:]),shape=shape)
  names=g['features']['name'][:].astype(str); idx={n:i for i,n in enumerate(names)}
  # per-cell normalization
  tot=np.asarray(X.sum(axis=0)).ravel().astype(float); scale=1e4/np.maximum(tot,1)
  # selected rows, dense cells x genes
  rr=[idx[x] for x in markers]
  sub=X[rr,:].T.toarray().astype(float)*scale[:,None]
  l=np.log1p(sub)
  es=l[:,[markers.index(x) for x in exc]].mean(axis=1)
  ins=l[:,[markers.index(x) for x in inh]].mean(axis=1)
  cls=np.where(es-ins>0.15,'excitatory',np.where(ins-es>0.15,'inhibitory','ambiguous'))
  # counts per subtype
  for c in ['excitatory','inhibitory','ambiguous']:
   sel=cls==c
   if sel.sum()==0: continue
   # sum raw counts for MAPT and all genes
   Xc=X[:,sel]
   sums=np.asarray(Xc.sum(axis=1)).ravel()
   for gene in ['MAPT','RBFOX3','SNAP25','SLC17A7','GAD1']:
    i=idx[gene]; res.append({'gsm':m['gsm'],'donor':m['donor'],'sort':m['sort'],'group':m['group'],'is_primary':m['is_primary'],'subtype':c,'gene':gene,'count':int(sums[i]),'total_umi':int(sums.sum()),'n_cells':int(sel.sum())})
  cellstats.append({'gsm':m['gsm'],'donor':m['donor'],'sort':m['sort'],'group':m['group'],'is_primary':m['is_primary'],'n_cells':len(cls),'n_exc':int((cls=='excitatory').sum()),'n_inh':int((cls=='inhibitory').sum()),'n_amb':int((cls=='ambiguous').sum()),'median_umi':float(np.median(tot))})
r=pd.DataFrame(res); r['cpm']=r['count']/r['total_umi']*1e6; r['log2cpm']=np.log2(r['cpm']+1)
r.to_csv(f'{OUT}/GSE129308_subtype_pseudobulk.tsv',sep='\t',index=False)
cs=pd.DataFrame(cellstats); cs.to_csv(f'{OUT}/GSE129308_subtype_cellstats.tsv',sep='\t',index=False)
print('cell subtype counts')
print(cs.groupby(['group','sort'])[['n_cells','n_exc','n_inh','n_amb']].sum().to_string())
# paired primary AD, subtype-specific
out=[]
for subtype in ['excitatory','inhibitory','ambiguous']:
 for gene in ['MAPT','RBFOX3','SNAP25','SLC17A7','GAD1']:
  x=r[(r.is_primary)&(r.group=='AD')&(r.sort.isin(['MAP2','AT8']))&(r.subtype==subtype)&(r.gene==gene)]
  p=x.pivot(index='donor',columns='sort',values='log2cpm').dropna()
  if len(p)<3: continue
  d=p['AT8']-p['MAP2']; t,pv=stats.ttest_rel(p['AT8'],p['MAP2'])
  out.append({'subtype':subtype,'gene':gene,'n_donors':len(p),'mean_diff':d.mean(),'median_diff':d.median(),'paired_t':t,'paired_p':pv,'mean_AT8':p.AT8.mean(),'mean_MAP2':p.MAP2.mean()})
o=pd.DataFrame(out); o.to_csv(f'{OUT}/GSE129308_subtype_AD_AT8_vs_MAP2.tsv',sep='\t',index=False)
print('\npaired subtype results'); print(o.to_string(index=False))
