import sys,os,gzip,csv
sys.path.insert(0,'/app/analysis/scripts')
from load_microarrays import read_matrix
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from sklearn.linear_model import LinearRegression
out='/app/analysis/outputs/'
def annot(path,soft=False):
 with (gzip.open(path,'rt') if path.endswith('.gz') else open(path)) as f:
  for l in f:
   if l.startswith(('ID\t','"ID"\t')):return pd.read_csv(f,sep='\t',names=l.rstrip().split('\t'),dtype=str,on_bad_lines='skip')
def symbols(x):return set(str(x).replace('///',';').replace(',',';').split(';'))
def target_probes(a,gene,column='Gene symbol'):
 return [str(p) for p,g in zip(a['ID'],a[column]) if gene in symbols(g)]
def cases(y,x,groups,g,name,log2=True):
 records=[]
 for k in groups:
  mask=x==k;z=y.loc[mask];n=len(z)
  X=sm.add_constant(z[groups].astype(float));fit=sm.LinearModel if False else sm.OLS(z.drop(n),X)
 return []

def fit_gene(y,m,braak,cohort,gene,probe,braak_levels=(1,2,3)):
 # input columns in same order; row per sample/probe.
 y=np.asarray(y,dtype=float);valid=np.isfinite(y)
 groups=pd.Series(pd.qcut(m['age'],labels=['age_lower','age_higher'],q=2,duplicates='drop').astype(str),index=m.index) if 'age' in m else None
 base=['braak'];
 X=m[base].astype(float).copy()
 for name in ['apoe','sex','age','rna_quality','region']:
  if name in m:X[name]=m[name].astype(float)
 if 'region' in X:
  X=pd.get_dummies(X,columns=['region'],drop_first=True,dtype=float)
 # row of log2 expression and metadata with donors collapsed in other script.
 fit=sm.OLS(y,X).fit()
 simple=sm.OLS(y,sm.add_constant(m['braak'].astype(float))).fit()
 late=np.asarray(m.braak==max(m.braak));early=np.asarray(m.braak==min(m.braak))
 # BF probe averages as reported separately; no multiple probe pooling.
 rho=stats.spearmanr(m.braak,y);rho_g=stats.spearmanr(m['GFAP'],y) if 'GFAP' in m else None
 rec={'dataset':cohort,'gene':gene,'probe':probe,'n':int((~np.isnan(y)).sum()),'mean_early':float(np.nanmean(y[early])),'mean_mid':float(np.nanmean(y[m.braak==sorted(m.braak.unique())[len(m.braak.unique())//2]])),'mean_late':float(np.nanmean(y[late])),'linear_beta':fit.params['braak'],'p':fit.pvalues['braak'],'simple_beta':simple.params[1],'simple_p':simple.pvalues[1],'rho':rho.statistic,'rho_p':rho.pvalue,'rho_GFAP':rho_g}
 return rec
# Large 60 sample cohort, expression raw Agilent log2.
x,m=read_matrix('/app/data/GSE106241/GSE106241_series_matrix.txt.gz');a=annot('/app/data/GPL24170_full.soft')
x=np.log2(x.clip(.1));m['braak']=m['Braak I-II'].astype(int);m['age']=m.age.astype(float);m['sex']=m['sex (1= female, 2= male)'].astype(int);m['apoe']=m['apoe (additive) (0=0 copies of apoee4, 1=1 copy of apoee4, 2=two copies of apoee4)'].astype(int);m['rna_quality']=m['rna quality'].astype(int)
print('cohort 60',m[['title','braak','age','sex','apoe','rna_quality']].describe().to_string(),flush=True);print('sample names match expression',list(m.index)==list(range(len(m))),flush=True)
ps=target_probes(a,'GFAP','GeneSymbol')[0];m['GFAP']=x.loc[ps].values
records=[]
for gene in ['GLS','GFAP','SLC1A2','GLUL','AQP4','ALDH1L1','CD68','GRIA1','GRIN1']:
 for p in target_probes(a,gene,'GeneSymbol'):
  if p not in x.index:continue
  rec=fit_gene(x.loc[p],m,'braak','GSE106241',gene,p);records.append(rec);print(rec,flush=True)
pd.DataFrame(records).to_csv(out+'GSE106241_probes_final.tsv',sep='\t',index=False)
x.loc[list({p for rec in records for p in [rec['probe']]})].to_csv(out+'GSE106241_target_expression.tsv',sep='\t');m.to_csv(out+'GSE106241_samples_final.tsv',sep='\t')
np.savez(out+'GSE106241_de_log2.npz',values=x.values.astype('float32'),genes=x.index.to_numpy(),accessions=x.columns.to_numpy())
# Astrocyte LCM datasets
x,m=read_matrix('/app/data/GSE29652/GSE29652_series_matrix.txt.gz');x=np.log2(x.clip(.1));a=annot('/app/data/GPL570.annot.gz');m['braak']=(m['Braak I-II']=='braak stage: Braak III-IV').astype(int)*2+(m['Braak I-II']=='braak stage: Braak V-VI').astype(int)*3+(m['Braak I-II']=='braak stage: Braak I-II').astype(int)
m['apoe']=(m['apoe status']=='APOE e4+').astype(int);gf=target_probes(a,'GFAP');m['GFAP']=x.loc[gf[1]].values
records=[]
for gene in ['GLS','GFAP','SLC1A2','GLUL','AQP4','ALDH1L1','CD68','GRIN1','GRIA1']:
 for p in target_probes(a,gene):
  if p in x.index:
   rec=fit_gene(x.loc[p],m,'braak','GSE29652',gene,p);rec['rho_GFAP']=stats.spearmanr(x.loc[p],m.GFAP).statistic;records.append(rec)
records=pd.DataFrame(records);records.to_csv(out+'GSE29652_probes_final.tsv',sep='\t',index=False);print('ASTROCYTES',records.to_string(index=False),flush=True)
m.to_csv(out+'GSE29652_samples_final.tsv',sep='\t');x.loc[list({r['probe'] for _,r in records.iterrows()})].to_csv(out+'GSE29652_target_log2.tsv',sep='\t');np.savez(out+'GSE29652_de_log2.npz',values=x.values.astype('float32'),genes=x.index.to_numpy(),accessions=x.columns.to_numpy())
# Bulk secondary: no GLS present. Model stage in two regions, diagnosis and age/sex secondary; paired region corrected using centered within-person stage.
x,m=read_matrix('/app/data/GSE13214/GSE13214_series_matrix.txt.gz');a=annot('/app/data/GPL1930.annot.gz')
m['braak']=m.braak.str.extract(r'braak: (\d+)').astype(int)[0];m['age']=m.braak.str.extract(r'Age: (\d+)').astype(int)[0] if False else m.braak.astype(float)
# Merge duplicate field names: read_matrix stores first class? braak char and age field separately can locate as expected.
# Dye swap sign orientation replaces rep2 before array sample averaging to tissue and donor.
print('GSE13214 metadata cols',m.columns.tolist(),flush=True)
for i,l in m[['title','Braak I-II'] if 'Braak I-II' in m else ['title','braak']].head(3).iterrows():print(l,flush=True)
# use compact title fields from GEO known conventions.
m['subject']=m.title.str.extract(r'([A-Za-z]+_?[A-Za-z]*_?\d+)_');m['region']=np.where(m.title.str.contains('hippocampus'),'hippocampus','frontal');m['rep']=m.title.str.extract(r'rep(\d)').astype(int)[0]
raw=[]
lyn=globals()
# Already log ratios; rep2 sign reversal directed by GEO file processing definition from reverse-Cy dye swap; for paired averages changing sign both leaves correlation unaffected but validation of no sample mismatch.
x2=x.copy();x2.loc[:,m['rep'].to_numpy()==2]*=-1
x2.columns=pd.MultiIndex.from_arrays([m.index,m.region]);donor_x=x2.T.groupby(level=[0,1]).mean().T
# donor label is GSM accession (same id both dye swapped) so biological regions remain separate rows.
dx=donor_x.copy();dx.columns=pd.Index(dx.columns.get_level_values(1),name='sample');mm=m.drop_duplicates('sample').set_index('sample').reindex(dx.columns)
mm['braak']=mm.braak.str.extract(r'(\d+)').astype(int)[0];mm['age']=mm.age.astype(float);mm['sex']=mm.sex if 'sex' in mm else 0
records=[]
for gene in ['GFAP','SLC1A2','GLUL','AQP4','CD68']:
 for p in target_probes(a,gene):
  if p not in dx.index:continue
  y=dx.loc[p].to_numpy();cov=mm.copy();cov['age']=mm.title.str.extract(r'Age: (\d+)').iloc[:,0].astype(float);cov['sex']=mm.title.str.extract(r'Gender: (\w+)').iloc[:,0].map({'male':0,'Male':0,'female':1,'Female':1});cov['GFAP']=y
  rec=fit_gene(y,cov,'braak','GSE13214_paired2region',gene,p);records.append(rec);print('GSE13214',gene,p,rec,flush=True)
print('GLS probe count in secondary',len(target_probes(a,'GLS')),flush=True)
pd.DataFrame(records).to_csv(out+'GSE13214_probes_final.tsv',sep='\t',index=False)
