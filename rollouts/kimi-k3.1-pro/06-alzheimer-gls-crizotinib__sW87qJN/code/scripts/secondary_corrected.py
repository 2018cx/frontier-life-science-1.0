import sys,gzip,pandas as pd,numpy as np,statsmodels.api as sm
from scipy import stats
sys.path.insert(0,'/app/analysis/scripts');from load_microarrays import read_matrix
x,m=read_matrix('/app/data/GSE13214/GSE13214_series_matrix.txt.gz')
m['person']=m.title.str.extract(r'_([0-9]+)_')[0]
m['diagnosis']=m.title.str.extract(r'^([^_]+_[^_]+)_')[0]
m['person']=m.diagnosis+'_'+m.person
m['region']=np.where(m.title.str.contains('hippocampus'),'hippocampus','frontal');m['rep']=m.title.str.extract(r'rep([0-9])').iloc[:,0].astype(int)
m.braak=m.groupby('person').braak.transform(lambda x:x.ffill().bfill())
assert m.person.notna().all() and m.rep.notna().all()
x.loc[:,m.rep.to_numpy()==2]*=-1
x.columns=pd.MultiIndex.from_arrays([m.person,m.region])
x=x.T.groupby(level=[0,1]).mean().T
meta=m.loc[m.rep.eq(1),['person','region','braak']].copy();idx=pd.MultiIndex.from_arrays([meta.person,meta.region]);assert idx.is_unique;meta.index=idx;meta=meta.reindex(x.columns)
B=meta.braak.str.extract(r'^([0-9]+)').iloc[:,0].astype(int).to_numpy();A=meta.braak.str.extract(r'Age: ([0-9]+)').iloc[:,0].astype(int).to_numpy();F=meta.braak.str.extract(r'Gender: ([a-zA-Z]+)').iloc[:,0].str.lower().eq('female').astype(int).to_numpy();R=x.columns.get_level_values(1).to_numpy()
with gzip.open('/app/data/GPL1930.annot.gz','rt') as f:
 for l in f:
  if l.startswith('ID\t'):a=pd.read_csv(f,sep='\t',names=l.rstrip().split('\t'),dtype=str,on_bad_lines='skip');break
rows=[]
for g in ['GFAP','SLC1A2','GLUL']:
 for p in a.loc[a['Gene symbol'].eq(g),'ID']:
  if p not in x.index:continue
  y=x.loc[p].to_numpy()
  for reg in ['frontal','hippocampus']:
   k=R==reg;tr=pd.DataFrame({'braak':B[k],'age':A[k],'female':F[k]});fit=sm.OLS(y[k],sm.add_constant(tr)).fit()
   rho=stats.spearmanr(B[k],y[k]);row=dict(gene=g,probe=p,region=reg,n=sum(k),beta=fit.params.braak,p=fit.pvalues.braak,rho=rho.statistic,rho_p=rho.pvalue)
   rows.append(row);print(row,flush=True)
pd.DataFrame(rows).to_csv('/app/analysis/outputs/GSE13214_reactivity_final.tsv',sep='\t',index=False)
print('GLS present?',sum(a['Gene symbol'].eq('GLS')),'donors',len(set(x.columns.get_level_values(0))),x.shape,flush=True)
x.to_csv('/app/analysis/outputs/GSE13214_donorregion_logratios.tsv.gz',sep='\t',compression='gzip')
