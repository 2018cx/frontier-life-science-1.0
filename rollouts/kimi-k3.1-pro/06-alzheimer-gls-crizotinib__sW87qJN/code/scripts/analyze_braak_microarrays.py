import gzip,csv,re,json,os
import pandas as pd,numpy as np
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
base='/app/'
def load_series(series,annotation,log=False):
 traits=[];accessions=[]
 with gzip.open(f'{base}data/{series}/{series}_series_matrix.txt.gz','rt') as f:
  titles=[]
  for line in f:
   if line.startswith('!Sample_title'):titles=next(csv.reader([line],delimiter='\t',quotechar='"'))[1:]
   if line.startswith('!Sample_characteristics_ch1'):traits.append(next(csv.reader([line],delimiter='\t',quotechar='"'))[1:])
   if line.startswith('!series_matrix_table_begin'):break
  clean=(line for line in f if not line.startswith('!'))
  clean=iter(clean);h=[x.strip(chr(34)) for x in next(clean).rstrip().split('\t')]
  import io
  e=pd.read_csv(io.StringIO(''.join(clean)),sep='\t',names=h,header=None,na_values=['null','NA'],quotechar='"')
  if 'ID_REF' not in e:raise ValueError(e.head())
  e=e.set_index('ID_REF').astype(float)
 e.index=e.index.astype(str)
 metadata=pd.DataFrame({'sample':titles})
 for i,row in enumerate(traits):
  value=[x.split(': ',1)[1] for x in row]
  key=[x.split(': ',1)[0] for x in row]
  for j,k in enumerate(key):metadata.loc[:,k]=value if j==0 else metadata[k]
 # Annotation uses exact starts to preserve semicolon absent platform IDs.
 with (gzip.open(annotation,'rt') if annotation.endswith('.gz') else open(annotation)) as f:
  for line in f:
   if line.startswith(('ID\t','"ID"\t')):
    annot=pd.read_csv(f,sep='\t',names=line.rstrip().split('\t'),dtype=str,on_bad_lines='skip');break
 if log:e=np.log2(e.clip(lower=.1))
 return e,metadata,annot
out='/app/analysis/outputs/'
# 60 donor, 7 Braak category human temporal cortical arrays.
e,m,a=load_series('GSE106241','/app/data/GPL24170_full.soft',log=True)
m['braak']=m['braak stage'].astype(int);m['age']=m['age'].astype(int);m['sex']=m['sex (1= female, 2= male)'].astype(int);m['apoe']=m['apoe (additive) (0=0 copies of apoee4, 1=1 copy of apoee4, 2=two copies of apoee4)'].astype(int);m['rna_quality']=m['rna quality'].astype(int)
cols=['sample','braak','age','sex','apoe','rna_quality'];m.to_csv(out+'GSE106241_metadata.tsv',sep='\t',index=False)
a['probe']=a['ID'].astype(str).str.strip()
print('COHORT_GSE106241',m[cols].shape,'probe count',len(a),'expression range',np.nanmin(e.values),np.nanmax(e.values),flush=True)
probe_records=[]
for gene in ['GLS','GFAP','SLC1A2','GLUL','AQP4','ALDH1L1','CD68','GRIA1','GRIN1']:
 p=a[a['GeneSymbol'].fillna('').eq(gene)].probe.tolist()
 for probe in p:
  if probe not in e.index:continue
  y=e.locprobe if False else e.loc[probe].astype(float); valid=y.notna()
  res=sm.OLS(y[valid],sm.add_constant(m.loc[valid,['braak','age','sex','apoe','rna_quality']].astype(float))).fit()
  simple=sm.OLS(y[valid],sm.add_constant(m.loc[valid,['braak']].astype(float))).fit()
  means=pd.Series(2**y).groupby(m.braak).agg(['count','mean','median'])
  result=dict(dataset='GSE106241',gene=gene,probe=probe,raw_means=means['mean'].to_dict(),log2means=y.groupby(m.braak).mean().to_dict(),n=int(res.nobs),beta_braak_adjusted=res.params['braak'],p_braak_adjusted=res.pvalues['braak'],beta_braak_simple=simple.params['braak'],p_braak_simple=simple.pvalues['braak'],rho_braak=stats.spearmanr(y[valid],m.loc[valid,'braak']).statistic,rho_GFAP=np.nan)
  pGFAP=a[a['GeneSymbol'].fillna('').eq('GFAP')].probe.tolist();pGFAP=[x for x in pGFAP if x in e.index]
  if pGFAP:result['rho_GFAP']=stats.spearmanr(y[valid],e.loc[pGFAP[0]][valid]).statistic
  probe_records.append(result);print(result,flush=True)
pd.DataFrame(probe_records).to_csv(out+'GSE106241_target_probes.tsv',sep='\t',index=False)
# Store targeted expression to facilitate alternative probe tests.
ps=set(a[a['GeneSymbol'].fillna('').isin(['GLS','GFAP','SLC1A2','GLUL','AQP4','ALDH1L1','CD68','GRIA1','GRIN1'])].probe)
e.loc[e.index.isin(ps)].to_csv(out+'GSE106241_targets_log2.tsv.gz',sep='\t',compression='gzip')
np.savez(out+'GSE106241_all_log2.npz',values=e.values.astype('float32'),probe=e.index.to_numpy(),sample=np.array(m['sample']))
