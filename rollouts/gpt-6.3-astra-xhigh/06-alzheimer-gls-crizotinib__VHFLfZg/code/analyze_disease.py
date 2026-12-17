from pathlib import Path
import gzip,csv,re, json, warnings
import numpy as np, pandas as pd
from scipy.stats import spearmanr
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
ROOT=Path('/app/analysis/raw'); OUT=Path('/app/analysis/tables');OUT.mkdir(parents=True,exist_ok=True)

def read_meta(p,expected):
 rows={}
 for line in gzip.open(p,'rt'):
  if line.startswith('!series_matrix_table_begin'):break
  if not line.startswith('!Sample_'):continue
  tag,raw=line.rstrip('\r\n').split('\t',1)
  vals=next(csv.reader([raw],delimiter='\t'))
  vals=[v.strip('"') for v in vals]
  if len(vals)!=expected:continue
  if tag in ('!Sample_title','!Sample_geo_accession','!Sample_source_name_ch1'):rows[tag]=vals
  if tag.startswith('!Sample_characteristics'):
   k=vals[0].split(':',1)[0].strip().lower()
   rows.setdefault(k,vals)
 return pd.DataFrame({k:v for k,v in rows.items()})

def matrix(p):
 out={}
 with gzip.open(p,'rt') as f:
  for line in f:
   if line.startswith('"ID_REF"') or line.startswith('ID_REF\t'):
    header=next(csv.reader([line],delimiter='\t')); header=[x.strip('"') for x in header];
    # numeric body row is large, make indexed array directly
    ids=[]; vals=[]
    for r in csv.reader(f,delimiter='\t'):
     if len(r)!=len(header):continue
     ids.append(r[0].strip('"'));vals.append(np.asarray(r[1:],dtype=float))
    return pd.DataFrame(np.vstack(vals),index=ids,columns=header[1:])
 raise ValueError('matrix table not found')

def encode(d, cols):
 m={}
 for c in cols:
  if c not in d:return
  v=d[c].astype(str).str.strip()
  m[c]=v
 return m

def fit_many(df,features,formula,cluster='donor'):
 rr=[]
 for f in features:
  if f not in df:continue
  x=df.dropna(subset=[f]).copy()
  try:
   raw=smf.ols(f'Q("{f}") ~ {formula}',data=x)
   used=x.loc[raw.data.row_labels]
   m=raw.fit(cov_type='cluster',cov_kwds={'groups':used[cluster]})
   for term in m.params.index:
    if term in ('stage','stage_num','Braak') or term.startswith('C(stage_cat)'):
     rr.append({'feature':f,'term':term,'estimate':m.params[term],'se':m.bse[term],'p':m.pvalues[term],'n':int(m.nobs),'donors':int(x[cluster].nunique()),'r2':m.rsquared})
  except Exception as e:print('MODEL FAIL',f,e)
 res=pd.DataFrame(rr)
 if len(res):res['q_BH']=multipletests(res.p,method='fdr_bh')[1]
 return res

# Illumina GSE118553: donor-level AD continuum across 4 regions; normalized platform values.
p=ROOT/'GSE118553_series_matrix.txt.gz'
if not p.exists():p=ROOT/'GSE118553_series_matrix.txt.part'
meta=read_meta(p,401);print('118553 metadata',meta.shape,meta.columns.tolist(),flush=True)
expr=matrix(p); print('118553 expr',expr.shape,flush=True)
if 'ILMN_2188722' in expr.index: gls=expr.loc['ILMN_2188722']
elif 'ILMN_2188722' in expr.index:gls=expr.loc['ILMN_2188722']
else:
 with gzip.open(ROOT/'GPL10558.annot.gz','rt') as f:
  skip=next(i for i,line in enumerate(f) if line.startswith('ID\t'))
 ann=pd.read_csv(ROOT/'GPL10558.annot.gz',sep='\t',dtype=str,low_memory=False,skiprows=skip).set_index('ID')
 ids=ann.index[ann['Gene symbol'].eq('GLS')].tolist(); print('GLS illumina ids',ids,flush=True);gls=expr.loc[ids].median(axis=0)
d=meta.copy();d['expr']=gls.reindex(d['!Sample_geo_accession']).to_numpy() if '!Sample_geo_accession' in d else gls.to_numpy()
for c in ('age','gender','individual','tissue','disease state'):
 if c in d: d[c]=d[c].str.replace(r'^[^:]+:\s*','',regex=True)
d['age']=pd.to_numeric(d['age'],errors='coerce');d['donor']=d['individual'] if 'individual' in d else d.get('!Sample_title',pd.Series(range(len(d))))
d['roi']=d['tissue'] if 'tissue' in d else d.get('!Sample_source_name_ch1','NA')
status=d['disease state'].str.lower();d['stage_num']=status.map({'control':0,'asymad':1,'ad':2})
print('118553 groups',d.groupby(['disease state','roi'],observed=True).agg(n=('expr','size'),donors=('donor','nunique'),mean=('expr','mean'),sd=('expr','std')).to_string(),flush=True)
models=[]
for form,label in [('stage_num + age + C(gender) + C(roi)','trend'),('C(stage_num) + age + C(gender) + C(roi)','categorical')]:
 r=fit_many(d,['expr'],form);r.insert(0,'model',label);models.append(r)
# within-region, same adjustment for stage/sex/age; only AD for each one-cohort test
for roi in d.roi.unique():
 x=d[d.roi.eq(roi)].copy();r=fit_many(x,['expr'],'stage_num + age + C(gender)');r.insert(0,'model',f'region:{roi}');models.append(r)
pd.concat(models,ignore_index=True).to_csv(OUT/'GSE118553_GLS_models.csv',index=False)

# Affymetrix GSE84422 GPL96 has 951 region samples and Braak scores, clustered by donor.
p=ROOT/'GSE84422-GPL96_series_matrix.txt.gz'
if not p.exists():p=ROOT/'GSE84422-GPL96_series_matrix.txt.part'
meta=read_meta(p,951);print('84422 metadata',meta.shape,meta.columns.tolist(),flush=True)
expr=matrix(p);print('84422 expr',expr.shape,flush=True)
with gzip.open(ROOT/'GPL96.annot.gz','rt') as f:
 skip=next(i for i,line in enumerate(f) if line.startswith('ID\t'))
ann=pd.read_csv(ROOT/'GPL96.annot.gz',sep='\t',dtype=str,low_memory=False,skiprows=skip).set_index('ID');ids=ann.index[ann['Gene symbol'].eq('GLS')].tolist();print('GLS Affy probes',ids,flush=True)
# Use all known GLS probes; estimate each separately to expose probe dependence.
for id in ids: print('84422 probe',id,'mean',expr.loc[id].mean(),'sd',expr.loc[id].std(),flush=True)
d=meta.copy()
for c in d.columns:
 if c.startswith('!Sample_'):continue
 d[c]=d[c].str.replace(r'^[^:]+:\s*','',regex=True)
for c in ('age','postmortem interval minutes','ph','braak neurofibrillary tangle score','clinical dementia rating','sum of neurofibrillary tangles density in multiple brain regions','sum of cerad rating scores in multiple brain regions','average neuritic plaque density'):
 if c in d:d[c]=pd.to_numeric(d[c],errors='coerce')
d['donor']=d['subject id'];d['stage_num']=d['braak neurofibrillary tangle score'];d['roi']=d['brain region']
# add expression per probe and median; original samples are normalized independently by region, add fixed effects.
for id in ids: d[id]=expr.loc[id].reindex(d['!Sample_geo_accession']).to_numpy() if '!Sample_geo_accession' in d else expr.loc[id].to_numpy()
d['GLS_probe_median']=d[ids].median(axis=1)
# Primary cortical/hippocampal set: omit anatomical sample with no CNS cortex? Include every ROI, adjust ROI explicitly.
base=['age','postmortem interval minutes','ph','sex','race','roi']
for c in base:
 if c not in d:print('missing covar',c,flush=True)
cov=' + '.join(['stage_num']+[f'C({c})' for c in ('sex','race','roi')]+['age','Q("postmortem interval minutes")','ph'])
res=fit_many(d,ids+['GLS_probe_median'],cov,cluster='donor');res.to_csv(OUT/'GSE84422_GLS_Braak_models.csv',index=False)
print('84422 disease stage models\n',res.to_string(index=False),flush=True)
# Restricted cerebellum control vs neocortex/hippocampus sensitivity
cort=d[~d.roi.str.contains('cerebell',case=False,na=False)].copy()
r=fit_many(cort,ids+['GLS_probe_median'],cov,cluster='donor');r.insert(0,'subset','noncerebellar');
r.to_csv(OUT/'GSE84422_GLS_Braak_non_cerebellar.csv',index=False)
print('84422 restricted\n',r.to_string(index=False),flush=True)

# Single-nucleus GSE138852: cell-level raw counts; aggregate by biological run and cell type.
covpath=ROOT/'GSE138852_covariates.csv.gz';cntpath=ROOT/'GSE138852_counts.csv.gz'
if covpath.exists() and cntpath.exists():
 cv=pd.read_csv(covpath,index_col=0); print('138852 covars',cv.shape,cv.columns.tolist(),cv['oupSample.cellType'].value_counts().head(10).to_dict(),cv['oupSample.batchCond'].value_counts().to_dict(),flush=True)
 # genes may be symbols in this file, restrict reads only to named row gene symbols. 
 wanted=['GLS','GLS2','GFAP','AQP4','SLC1A2','SLC1A3','C3','CHI3L1','SERPINA3','VIM','GJA1','SLC17A7','GRIN1','GRIN2A','GRIN2B','CASP3','HSPA5','ATF4','HOMER1']
 header=pd.read_csv(cntpath,nrows=0).columns.tolist();print('138852 matrix shape estimate headers',len(header),flush=True)
 use=[header[0]]+[x for x in header[1:] if x in cv.index]
 c=pd.read_csv(cntpath,index_col=0,usecols=use).loc[lambda z:z.index.isin(wanted)]; print('138852 gene subset',c.shape,c.index.tolist(),flush=True)
 obs=cv.loc[c.columns].copy();obs['cell']=obs.index
 # sample/run ID is suffix after final underscore and barcode; derive from known cell ID suffix e.g _AD5_AD6
 obs['library']=obs.index.str.split('_').str[-2:].str.join('_')
 # Explicit cell-type pseudobulk: sum counts per library × class, raw gene counts -> counts-per-million within pseudobulk.
 sums=c.T.join(obs[['oupSample.batchCond','oupSample.cellType','oupSample.subclustID','library']]).groupby(['library','oupSample.batchCond','oupSample.cellType']).sum(numeric_only=True)
 ncell=obs.groupby(['library','oupSample.batchCond','oupSample.cellType']).size().rename('n_cells')
 lcp=np.log2(sums.div(sums.sum(axis=1),axis=0)*1e6+0.5).join(ncell).reset_index()
 lcp.to_csv(OUT/'GSE138852_pseudobulk_cells.csv',index=False)
 print('138852 pseudobulk selected\n',lcp[lcp['oupSample.cellType'].str.contains('astro|neur',case=False)].to_string(index=False),flush=True)
 if 'GLS' in lcp:
  astro=lcp[lcp['oupSample.cellType'].str.contains('astro',case=False)].copy();print('138852 GLS Astro summary',astro.groupby('oupSample.batchCond').GLS.agg(['count','mean','std']).to_string(),flush=True)
