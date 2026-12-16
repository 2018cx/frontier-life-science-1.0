"""Limited independent check using GSE352490 Xenium 480-plex matrices.
The panel lacks TYK2 and most ISGs; this is reported as a scope limitation, not a pathway replication."""
import os,glob,re,h5py
import numpy as np,pandas as pd
from scipy.sparse import csc_matrix
import statsmodels.formula.api as smf
OUT='/app/analysis/tables';RAW='/app/data/raw/late'
# sample metadata from GEO SOFT
s=open('/app/data/raw/GSE352490_1.txt').read().split('^SAMPLE = ');rows=[]
for b in s[1:]:
 acc=b.split('\n')[0].strip();title=re.search(r'!Sample_title = (.*)',b).group(1);chars=re.findall(r'!Sample_characteristics_ch1 = (.*)',b);d={'gsm':acc,'title':title}
 for c in chars:
  if ':' in c:
   k,v=c.split(':',1);d[k.strip()]=v.strip()
 rows.append(d)
meta=pd.DataFrame(rows);meta['stage']=meta['late stage'].str.extract(r'(\d)').astype(int);meta['age']=pd.to_numeric(meta.get('age'),errors='coerce');meta['female']=(meta['Sex'].str.lower()=='female').astype(int)
# counts
mats=[];genes=None;cellrows=[]
for p in sorted(glob.glob(RAW+'/*feature_matrix.h5')):
 f=h5py.File(p,'r');g=f['matrix'];shape=tuple(g['shape'][:]);M=csc_matrix((g['data'][:],g['indices'][:],g['indptr'][:]),shape=shape);names=np.array([x.decode() for x in f['matrix/features/name'][:]]);genes=names if genes is None else genes
 mp=p.replace('feature_matrix.h5','metadata.csv.gz');md=pd.read_csv(mp);assert len(md)==M.shape[1]
 qc=md.qc_pass.astype(bool).to_numpy();mats.append(np.asarray(M[:,qc].sum(axis=1)).ravel());cellrows.append({'file':os.path.basename(p),'n_cells':M.shape[1],'n_qc':int(qc.sum()),'n_genes':M.shape[0]})
X=np.vstack(mats);keys=[os.path.basename(p).split('_cell_feature')[0] for p in sorted(glob.glob(RAW+'/*feature_matrix.h5'))]
# map GSM from filename prefix
meta=meta.set_index('gsm').loc[[k.split('_')[0] for k in keys]].reset_index();meta['donor']=[k.split('_',1)[1].rsplit('_cell_feature',1)[0] for k in keys]
lib=X.sum(1);lc=np.log2((X+0.5)/(lib[:,None]+1)*1e6);d=meta.copy();d['log_nuclei']=np.log10(np.array([r['n_qc'] for r in cellrows]))
for gene in ['TYK2','IFITM3','OAS3','STAT3','B2M','TARDBP','UNC13A','STMN2','CXCL14']:
 if gene in genes:d[gene]=lc[:,np.where(genes==gene)[0][0]]
d['stage23']=(d.stage>=2).astype(int);d.to_csv(OUT+'/late_spatial_donor_scores.csv',index=False)
res=[]
for gene in ['TYK2','IFITM3','OAS3','STAT3','B2M','TARDBP','UNC13A','STMN2','CXCL14']:
 if gene not in d:continue
 z=d.dropna(subset=[gene,'age','female','log_nuclei']).copy();m=smf.ols(f'{gene} ~ stage23+age+female+log_nuclei',data=z).fit(cov_type='HC3');res.append({'gene':gene,'n':len(z),'coef_stage23':m.params['stage23'],'se':m.bse['stage23'],'p':m.pvalues['stage23']})
r=pd.DataFrame(res);r.to_csv(OUT+'/late_spatial_models.csv',index=False);print('samples',len(d),'stage counts',d.stage.value_counts().to_dict(),'genes',len(genes));print('panel has TYK2', 'TYK2' in genes,'ISG genes',[g for g in genes if g in ['IFITM3','OAS3','STAT3','B2M']]);print(r.to_string(index=False));print(pd.DataFrame(cellrows).to_string(index=False))
