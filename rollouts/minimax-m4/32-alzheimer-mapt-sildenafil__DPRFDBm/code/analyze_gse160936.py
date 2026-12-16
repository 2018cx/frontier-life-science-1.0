import os,glob,tarfile,gzip,io
import numpy as np,pandas as pd
from scipy import io as sio,sparse,stats
import statsmodels.api as sm
from geo_extract import clean
from geo_meta import sample_table
D='/app/data/raw/GSE160936'; OUT='/app/analysis/tables'; os.makedirs(OUT,exist_ok=True)
meta=clean(sample_table('/app/data/raw/GSE160936_series_matrix.txt.gz'))
meta['ptau_pct']=pd.to_numeric(meta['ptau_immunostaining_(%ptau_positive_cells)'],errors='coerce')
meta['amyloid_pct']=pd.to_numeric(meta['amyloid_immunostaining_(%area_stained)'],errors='coerce')
meta['braak']=pd.to_numeric(meta['braak_tangle_stage'],errors='coerce')
meta['region']=meta['brain_region_(somatosensory_or_entorhinal_cortex)']
meta['donor']=meta['title'].str.extract(r'^([^ ]+)')[0]
meta['file']=meta['gsm'].map(lambda x: glob.glob(f'{D}/{x}_*.tar.gz')[0])
meta.to_csv(f'{OUT}/GSE160936_metadata.tsv',sep='\t',index=False)
print('samples',meta.shape,'donors',meta.donor.nunique()); print(meta[['gsm','donor','disease_state','braak','region','ptau_pct','amyloid_pct']].to_string(index=False))
markers={
 'neuron':['RBFOX3','SNAP25','SYT1','STMN2','NEFL','NEFM'],
 'excitatory':['SLC17A7','CAMK2A','SATB2','RORB','CUX2','TBR1'],
 'inhibitory':['GAD1','GAD2','SLC6A1','VIP','PVALB','SST','LAMP5'],
 'astrocyte':['AQP4','GFAP','SLC1A2','ALDH1L1'],
 'oligodendrocyte':['MBP','PLP1','MOG','OLIG2'],
 'microglia':['AIF1','CSF1R','C3','TREM2'],
 'opc':['PDGFRA','CSPG4','VCAN'],
 'endothelial':['CLDN5','VWF','KDR','FLT1'],
}
G=['MAPT','MAP2','RBFOX3','SNAP25','SYT1','STMN2','NEFL','NEFM','SLC17A7','GAD1','PDE5A','PRKG1','GFAP','AIF1','C3','APOE','TREM2']
rows=[]; qc=[]; names0=None
for _,m in meta.iterrows():
 with tarfile.open(m['file'],'r:gz') as tf:
  members=tf.getmembers(); fmap={os.path.basename(x.name):x for x in members}
  ffeat=gzip.GzipFile(fileobj=tf.extractfile(fmap['features.tsv.gz']))
  feat=pd.read_csv(ffeat,sep='\t',header=None,names=['id','gene','type'])
  names=feat.gene.astype(str).values
  if names0 is None: names0=names
  elif not np.array_equal(names,names0): print('feature mismatch',m['gsm'])
  fmat=gzip.GzipFile(fileobj=tf.extractfile(fmap['matrix.mtx.gz']))
  X=sio.mmread(fmat).tocsr()
  if X.shape[0]!=len(names): raise RuntimeError((m['gsm'],X.shape,len(names)))
  idx={g:i for i,g in enumerate(names)}; tot=np.asarray(X.sum(axis=0)).ravel().astype(float); scale=1e4/np.maximum(tot,1)
  scores={}
  for k,gs in markers.items():
   rr=[idx[g] for g in gs if g in idx]
   scores[k]=np.log1p(X[rr,:].T.toarray().astype(float)*scale[:,None]).mean(axis=1) if rr else np.zeros(X.shape[1])
  labels=list(markers); smat=np.vstack([scores[k] for k in labels]).T; cls=np.array(labels)[smat.argmax(axis=1)]; cls=np.where(smat.max(axis=1)<0.15,'unassigned',cls)
  for c in sorted(set(cls))+['all']:
   s=np.ones(X.shape[1],dtype=bool) if c=='all' else cls==c; sums=np.asarray(X[:,s].sum(axis=1)).ravel()
   for g in G:
    if g in idx: rows.append({'gsm':m['gsm'],'donor':m['donor'],'disease_state':m['disease_state'],'region':m['region'],'braak':m['braak'],'ptau_pct':m['ptau_pct'],'amyloid_pct':m['amyloid_pct'],'celltype':c,'gene':g,'count':int(sums[idx[g]]),'total_umi':int(sums.sum()),'n_cells':int(s.sum())})
  qc.append({'gsm':m['gsm'],'donor':m['donor'],'n_cells':X.shape[1],'total_umi':int(tot.sum()),'median_umi':float(np.median(tot)),'n_neuron':int((cls=='neuron').sum()),'n_excitatory':int((cls=='excitatory').sum()),'n_inhibitory':int((cls=='inhibitory').sum()),'n_unassigned':int((cls=='unassigned').sum())})
r=pd.DataFrame(rows); r['cpm']=r['count']/r['total_umi']*1e6; r['log2cpm']=np.log2(r['cpm']+1); r.to_csv(f'{OUT}/GSE160936_celltype_pseudobulk.tsv',sep='\t',index=False)
q=pd.DataFrame(qc); q.to_csv(f'{OUT}/GSE160936_sample_qc.tsv',sep='\t',index=False)
print('\nQC'); print(q.groupby('donor').agg(n=('gsm','size'),cells=('n_cells','sum'),neurons=('n_neuron','sum')).to_string())
# donor-level averages across two regions
D=r.groupby(['donor','celltype','gene']).agg(log2cpm=('log2cpm','mean'),cpm=('cpm','mean'),n_cells=('n_cells','sum'),ptau_pct=('ptau_pct','mean'),amyloid_pct=('amyloid_pct','mean'),braak=('braak','mean'),disease_state=('disease_state','first')).reset_index()
D.to_csv(f'{OUT}/GSE160936_donor_celltype.tsv',sep='\t',index=False)
# correlations pTau vs MAPT / markers by celltype
out=[]
for ct in ['neuron','excitatory','inhibitory','astrocyte','microglia','oligodendrocyte','all']:
 x=D[D.celltype==ct]
 for g in ['MAPT','RBFOX3','SNAP25','NEFL','GFAP','C3','PDE5A']:
  z=x[x.gene==g][['ptau_pct','log2cpm','amyloid_pct','braak','disease_state']].dropna()
  if len(z)<5: continue
  rho,p=stats.spearmanr(z.ptau_pct,z.log2cpm); pear,pp=stats.pearsonr(z.ptau_pct,z.log2cpm)
  out.append({'celltype':ct,'gene':g,'n_donors':len(z),'spearman_rho':rho,'spearman_p':p,'pearson_r':pear,'pearson_p':pp,'ptau_range':f'{z.ptau_pct.min():.4g}-{z.ptau_pct.max():.4g}'})
o=pd.DataFrame(out); o.to_csv(f'{OUT}/GSE160936_ptau_assoc.tsv',sep='\t',index=False)
print('\npTau associations'); print(o.to_string(index=False))
# regression MAPT ~ pTau + region + disease + amyloid, donor-level (all cells and neuron)
reg=[]
for ct in ['all','neuron','excitatory']:
 x=D[D.celltype==ct]; z=x[x.gene=='MAPT'].copy()
 if len(z)<8: continue
 z['AD']=z.disease_state.eq('AD').astype(int); z['region_EC']=z.region.eq('EC').astype(int) if 'region' in z else 0
 # donor-level has no region; use sample-level for region-adjusted model
 rs=r[(r.celltype==ct)&(r.gene=='MAPT')].copy() if ct!='all' else r[r.gene=='MAPT'].copy()
 # all-cell rows are not present; use neuron etc only
 if ct=='all': continue
 rs['AD']=rs.disease_state.eq('AD').astype(int); rs['region_EC']=rs.region.eq('EC').astype(int)
 for cols,name in [(['ptau_pct','AD','region_EC','amyloid_pct'],'ptau_adjusted'),(['ptau_pct','AD','region_EC'],'ptau_adjusted_noamyloid')]:
  zz=rs[['log2cpm']+cols].dropna(); X=sm.add_constant(zz[cols].astype(float)); fit=sm.OLS(zz.log2cpm.astype(float),X).fit(cov_type='HC3')
  reg.append({'celltype':ct,'model':name,'n_samples':len(zz),'beta_ptau':fit.params['ptau_pct'],'se':fit.bse['ptau_pct'],'p':fit.pvalues['ptau_pct']})
pd.DataFrame(reg).to_csv(f'{OUT}/GSE160936_ptau_regression.tsv',sep='\t',index=False)
print('\nregression'); print(pd.DataFrame(reg).to_string(index=False))
