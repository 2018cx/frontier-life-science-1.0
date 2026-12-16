"""Build donor x region excitatory pseudobulk counts from public SEA-AD h5ad files.
Writes counts, metadata, and a manifest under /app/data/derived/seaad."""
import sys,os,glob,json,time
import numpy as np,pandas as pd
sys.path.insert(0,'/app/analysis')
from h5ad_lite import read_h5ad
RAW='/app/data/raw/seaad_glia'; OUT='/app/data/derived/seaad_glia';os.makedirs(OUT,exist_ok=True)
REGIONS=['MEC','MTG']
files=sorted(glob.glob(RAW+'/*.h5ad'))
counts={}; meta=[]; manifest=[]
for p in files:
 t=time.time(); X,obs,var,f=read_h5ad(p)
 sub=os.path.basename(p).replace('.h5ad','')
 # retain only requested regions, non-reference, and rows with nuclei
 mask=obs['Brain Region'].isin(REGIONS) & (~obs['Neurotypical reference'].astype(bool))
 idx=np.where(mask.to_numpy())[0]
 print(sub,'rows',len(obs),'selected',len(idx),'X',X.shape,flush=True)
 if len(idx)==0: continue
 o=obs.iloc[idx].copy(); x=X[idx]
 # group rows by donor-region; each row is one supertype/library pseudobulk
 key=(o['Donor ID'].astype(str)+'|'+o['Brain Region'].astype(str)).to_numpy()
 for k in np.unique(key):
  ii=np.where(key==k)[0]
  if k not in counts: counts[k]=np.zeros(X.shape[1],dtype=np.float64)
  counts[k]+=x[ii].sum(axis=0)
 # donor-region metadata, first row + total nuclei
 for k in np.unique(key):
  ii=np.where(key==k)[0]
  r=o.iloc[ii[0]].to_dict();r['donor_region']=k;r['n_nuclei']=int(o.iloc[ii]['Number of nuclei'].sum());r['n_rows']=len(ii);r['source_subclass']=sub
  meta.append(r)
 manifest.append({'file':os.path.basename(p),'n_rows':len(obs),'n_selected':len(idx),'n_genes':X.shape[1],'seconds':time.time()-t})
# ensure same gene order
var0=var['_index'].astype(str).to_numpy()
keys=sorted(counts)
mat=np.vstack([counts[k] for k in keys])
print('matrix',mat.shape,'genes',len(var0))
np.save(OUT+'/counts.npy',mat)
pd.DataFrame({'donor_region':keys}).to_csv(OUT+'/keys.csv',index=False)
pd.DataFrame(meta).to_csv(OUT+'/row_metadata.csv',index=False)
pd.DataFrame({'gene':var0,'gene_id':var['gene_ids'].astype(str).to_numpy()}).to_csv(OUT+'/genes.csv',index=False)
json.dump(manifest,open(OUT+'/manifest.json','w'),indent=1)
print('done',len(keys),'donor-region samples')
