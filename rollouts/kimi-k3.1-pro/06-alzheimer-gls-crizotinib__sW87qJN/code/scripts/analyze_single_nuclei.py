import gzip
import pandas as pd,numpy as np,csv,re,os
from scipy import stats
import statsmodels.api as sm
out='/app/analysis/outputs/'
with open('/app/data/GSE138852_gsm.soft') as f:
 for b in f.read().split('^SAMPLE = ')[1:]:
  vals={l.split(' = ',1)[0]:l.split(' = ',1)[1] for l in b.splitlines() if ' = ' in l}
  inds=vals.get('!Sample_characteristics_ch1','');print(vals)
cov=pd.read_csv('/app/data/GSE138852/GSE138852_covariates.csv.gz',index_col=0)
cov.columns=cov.columns.str.replace('oupSample.','',regex=False)
print('cells',cov.shape,'types',cov.cellType.value_counts().to_dict(),flush=True)
# Parse barcode terminal fields: AD5_AD6 => cannot separate AD5 and AD6 in a pooled FASTQ barcode alone.
# Sample labels only denote pool names; actual individual annotation is recoverable from barcode labels present in a count-supplement README if not, pool is unit.
cov['pool']=cov.index.str.split('_').str[-2]+'_'+cov.index.str.split('_').str[-1]
print('pools/nuclei\n',cov.groupby(['batchCond','pool']).size().to_string(),flush=True)
# Sum raw counts for all genes over nuclei into biosample pool and cell type. Raw files are normalized within cell type by sum only at reported donor-pseudobulk stage.
pseudobulk={};nuclei={};cell_totals={}
with gzip.open('/app/data/GSE138852/GSE138852_counts.csv.gz','rt') as f:
 r=csv.reader(f);samples=next(r)[1:]
 miss=[s for s in samples if s not in cov.index];assert not miss
 pools=cov.loc[samples,'pool'].to_numpy();ctypes=cov.loc[samples,'cellType'].to_numpy();disease=cov.loc[samples,'batchCond'].to_numpy()
 key_to_cols={}
 for i,(p,c) in enumerate(zip(pools,ctypes)):
  if c not in ['unID','endo','hyb'] and np.isreal(i):key_to_cols.setdefault((p,c),[]).append(i)
 totals=np.zeros(len(key_to_cols),dtype='float64');keys=list(key_to_cols)
 for row in r:
  if not row or row[0] in ['GLS','GFAP','SLC1A2','GLUL','AQP4','SNAP25','SYN1','INPP5D','GRIN1','GRIA1']:
   gene=row[0];a=np.asarray(row[1:],dtype=np.int64)
   if gene=='first_file_gene':pass
   for j,k in enumerate(keys):totals[j]=a[key_to_cols[k]].sum();nuclei[(gene,k)]=len(key_to_cols[k]);cell_totals[(gene,k)]=totals[j];pseudobulk[(gene,k)]=totals[j]
  if len(cell_totals)%1000000==0:print('progress',len(cell_totals),flush=True)
# Above per-gene totals require matching total raw RNA (not only selected genes), second pass sum all genes by pool type.
totals={};num={k:len(v) for k,v in key_to_cols.items()}
with gzip.open('/app/data/GSE138852/GSE138852_counts.csv.gz','rt') as f:
 r=csv.reader(f);header=next(r);totals={k:0 for k in keys};
 for row in r:
  a=np.asarray(row[1:],dtype=np.int64)
  for k in keys:totals[k]+=a[key_to_cols[k]].sum()
records=[]
for gene in ['GLS','GFAP','SLC1A2','GLUL','AQP4','SNAP25','SYN1','INPP5D','GRIN1','GRIA1']:
 for k in keys:
  records.append({'gene':gene,'pool':k[0],'cell_type':k[1],'disease':cov.loc[cov.pool==k[0],'batchCond'].iloc[0],'nuclei':num[k],'count':pseudobulk.get((gene,k),0),'pool_total_counts':totals[k],'CP10K':1e4*pseudobulk.get((gene,k),0)/totals[k]})
 df=None
pb=pd.DataFrame(records);pb.to_csv(out+'GSE138852_pseudobulk_counts.tsv',sep='\t',index=False)
with pd.option_context('display.max_rows',200):print('pseudobulk\n',pb.to_string(index=False),flush=True)
summary=[]
for ct in sorted(pb.cell_type.unique()):
 for gene in pb.gene.unique():
  z=pb[(pb.cell_type==ct)&(pb.gene==gene)].copy();z['logCP10K']=np.log2(z.CP10K+0.5);res=sm.OLS(z.logCP10K,sm.add_constant(z.disease.eq('AD').astype(int))).fit(cov_type='HC1')
  summary.append({'cell_type':ct,'gene':gene,'AD_n':sum(z.disease=='AD'),'control_n':sum(z.disease!='AD'),'beta_AD_log2CP10K':res.params.iloc[1],'p':res.pvalues.iloc[1],'AD_median':z.loc[z.disease=='AD','CP10K'].median(),'control_median':z.loc[z.disease!='AD','CP10K'].median()})
summary=pd.DataFrame(summary);summary.to_csv(out+'GSE138852_AD_tests.tsv',sep='\t',index=False)
with pd.option_context('display.max_rows',200):print('tests\n',summary.to_string(index=False),flush=True)
