import os,glob
import numpy as np,pandas as pd,h5py
from scipy import sparse,stats
from geo_extract import clean
from geo_meta import sample_table
D='/app/data/raw/GSE317746'; OUT='/app/analysis/tables'
meta=clean(sample_table('/app/data/raw/GSE317746_series_matrix.txt.gz'))
meta['file']=meta['gsm'].map(lambda x: glob.glob(f'{D}/{x}_*.h5')[0]); meta['group']=meta['diagnosis']
meta.to_csv(f'{OUT}/GSE317746_metadata.tsv',sep='\t',index=False)
markers={'neuron':['RBFOX3','SNAP25','SYT1','STMN2','NEFL','NEFM'],'excitatory':['SLC17A7','CAMK2A','SATB2','RORB','CUX2','TBR1'],'inhibitory':['GAD1','GAD2','SLC6A1','VIP','PVALB','SST','LAMP5'],'astrocyte':['AQP4','GFAP','SLC1A2','ALDH1L1'],'oligodendrocyte':['MBP','PLP1','MOG','OLIG2'],'microglia':['AIF1','CSF1R','C3','TREM2']}
G=['MAPT','RBFOX3','SNAP25','NEFL','PDE5A','GFAP','C3']
rows=[]; qc=[]
for _,m in meta.iterrows():
 with h5py.File(m['file'],'r') as f:
  g=f['matrix']; X=sparse.csc_matrix((g['data'][:],g['indices'][:],g['indptr'][:]),shape=tuple(g['shape'][:])); names=g['features']['name'][:].astype(str); idx={x:i for i,x in enumerate(names)}
  tot=np.asarray(X.sum(axis=0)).ravel().astype(float); scale=1e4/np.maximum(tot,1); scores={}
  for k,gs in markers.items():
   rr=[idx[x] for x in gs if x in idx]; scores[k]=np.log1p(X[rr,:].T.toarray().astype(float)*scale[:,None]).mean(axis=1) if rr else np.zeros(X.shape[1])
  labels=list(markers); sm=np.vstack([scores[k] for k in labels]).T; cls=np.array(labels)[sm.argmax(axis=1)]; cls=np.where(sm.max(axis=1)<.15,'unassigned',cls)
  for c in sorted(set(cls))+['all']:
   s=np.ones(X.shape[1],bool) if c=='all' else cls==c; sums=np.asarray(X[:,s].sum(axis=1)).ravel()
   for gene in G:
    if gene in idx: rows.append({'gsm':m['gsm'],'group':m['group'],'celltype':c,'gene':gene,'count':int(sums[idx[gene]]),'total_umi':int(sums.sum()),'n_cells':int(s.sum())})
  qc.append({'gsm':m['gsm'],'group':m['group'],'n_cells':X.shape[1],'total_umi':int(tot.sum()),'median_umi':float(np.median(tot))})
r=pd.DataFrame(rows); r['cpm']=r['count']/r['total_umi']*1e6; r['log2cpm']=np.log2(r['cpm']+1); r.to_csv(f'{OUT}/GSE317746_celltype_pseudobulk.tsv',sep='\t',index=False); pd.DataFrame(qc).to_csv(f'{OUT}/GSE317746_qc.tsv',sep='\t',index=False)
out=[]
for ct in ['all','neuron','excitatory','inhibitory']:
 for gene in G:
  x=r[(r.celltype==ct)&(r.gene==gene)]
  vals=[x[x.group==g].log2cpm.values for g in ['Control','AD','CBD','PSP']]
  if any(len(v)<2 for v in vals): continue
  f,p=stats.f_oneway(*vals); kw,pk=stats.kruskal(*vals)
  out.append({'celltype':ct,'gene':gene,'n':','.join(str(len(v)) for v in vals),'means':','.join(f'{v.mean():.4f}' for v in vals),'anova_p':p,'kruskal_p':pk})
o=pd.DataFrame(out); o.to_csv(f'{OUT}/GSE317746_group_tests.tsv',sep='\t',index=False)
print(o[o.gene.isin(['MAPT','RBFOX3','SNAP25','NEFL','PDE5A','GFAP','C3'])].to_string(index=False))
print('\nMAPT all values'); print(r[(r.celltype=='all')&(r.gene=='MAPT')][['gsm','group','n_cells','cpm','log2cpm']].to_string(index=False))
