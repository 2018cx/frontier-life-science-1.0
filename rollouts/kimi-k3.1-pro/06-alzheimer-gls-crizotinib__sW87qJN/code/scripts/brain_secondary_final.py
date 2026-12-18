import sys,gzip,pandas as pd,numpy as np
sys.path.insert(0,'/app/analysis/scripts');from load_microarrays import read_matrix
from scipy import stats
import statsmodels.api as sm
x,m=read_matrix('/app/data/GSE13214/GSE13214_series_matrix.txt.gz')
m['region']=np.where(m.title.str.contains("hippocampus"),"hippocampus","frontal cortex")
m['rep']=m.title.str.extract(r'rep(\d)').astype(int)[0]
m['person']=m.title.str.extract(r'_(\d+)_(?:frontal|hippocampus)').iloc[:,0]
m['diagnosis']=m.title.str.extract(r'^(definitive_Alzheimer|pathologic_Alzheimer|normal_brain|other_dementias)_').iloc[:,0]
m['diagnosis']=m['diagnosis'].str.replace(r'_(?:frontal|hippocampus).*','',regex=True)
assert m[['region','rep','person','diagnosis']].notna().all().all()
with gzip.open('/app/data/GPL1930.annot.gz','rt') as f:
 for l in f:
  if l.startswith('ID\t'):a=pd.read_csv(f,sep='\t',names=l.rstrip().split('\t'),dtype=str,on_bad_lines='skip');break
# Correct second reverse-hybridization channel then average dye pairs per subject-region
reverse=x.copy();reverse.loc[:,m.rep.to_numpy()==2]*=-1
reverse.columns=pd.MultiIndex.from_arrays([m.person,m.region,m.diagnosis]);reverse=reverse.T.groupby(level=[0,1,2]).mean().T
meta=m.drop_duplicates(['person','region']).set_index(['person','region'])
meta['braak_num']=meta.braak.str.extract(r'^(\d+)').iloc[:,0].astype(int);meta['age_num']=meta.braak.str.extract(r'Age: (\d+)').iloc[:,0].astype(int);meta['female']=meta.braak.str.extract(r'Gender: (\w+)').iloc[:,0].str.lower().eq('female').astype(int)
rows=[]
for gene in ['GFAP','SLC1A2','GLUL','CD68','GRIN1','GRIA1']:
 for p in a.loc[a['Gene symbol'].eq(gene),'ID']:
  if p not in reverse.index:continue
  for region in ['frontal cortex','hippocampus']:
   mask=reverse.columns.get_level_values(1)==region;person=reverse.columns[mask].get_level_values(0);mm=reverse.columns[mask].to_frame(index=False);mm.columns=['person','region','diagnosis']
   md=meta.reindex(list(zip(person,[region]*sum(mask))));y=reverse.loc[p,mask].values
   fit=sm.OLS(y,sm.add_constant(md[['braak_num','age_num','female']])).fit()
   row=dict(gene=gene,probe=p,region=region,n=len(y),n_donor=len(set(person)),beta_braak=fit.params.braak_num,p_braak=fit.pvalues.braak_num,rho=stats.spearmanr(y,md.braak_num).statistic,rho_p=stats.spearmanr(y,md.braak_num).pvalue)
   for group in set(mm.diagnosis):row[group]=y[mm.diagnosis.to_numpy()==group].mean()
   rows.append(row);print(row,flush=True)
pd.DataFrame(rows).to_csv('/app/analysis/outputs/GSE13214_factorized.tsv',sep='\t',index=False)
print('GLS probe count',sum(a['Gene symbol'].eq('GLS')),flush=True)
reverse.to_csv('/app/analysis/outputs/GSE13214_donorregion_logratios.tsv.gz',sep='\t',compression='gzip')
