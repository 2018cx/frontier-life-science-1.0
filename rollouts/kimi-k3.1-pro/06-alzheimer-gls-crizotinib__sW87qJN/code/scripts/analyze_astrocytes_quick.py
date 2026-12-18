import gzip,csv,re
import pandas as pd,numpy as np
from scipy import stats
import statsmodels.api as sm
series='app/data/GSE29652/GSE29652_series_matrix.txt.gz'
f=gzip.open('/'+series,'rt')
meta=[]; vals={t:[] for t in ['title','geo','char']}
keys={'!Sample_title':'title','!Sample_geo_accession':'geo','!Sample_characteristics_ch1':None}
rows=[]
for l in f:
 if l.startswith('!Sample_title'): titles=next(csv.reader([l],delimiter='\t',quotechar='"'))[1:]
 if l.startswith('!Sample_geo_accession'): acc=next(csv.reader([l],delimiter='\t',quotechar='"'))[1:]
 if l.startswith('!Sample_characteristics_ch1'):rows.append(next(csv.reader([l],delimiter='\t',quotechar='"'))[1:])
 if l.startswith('!series_matrix_table_begin'):break
r=csv.reader((l for l in f if not l.startswith('!')),delimiter='\t',quotechar='"');h=next(r)
e=pd.DataFrame(r,columns=h).set_index('ID_REF').replace(['null','NA'],np.nan).astype(float)
m=pd.DataFrame({'accession':acc,'title':titles,'stage':rows[2],'apoe':rows[3]});m['stage_code']=m.stage.map({'braak stage: Braak I-II':1,'braak stage: Braak III-IV':2,'braak stage: Braak V-VI':3});m['apoe4']=(m.apoe=='apoe status: APOE e4+').astype(int);m.to_csv('/app/analysis/outputs/GSE29652_metadata.tsv',sep='\t',index=False)
with gzip.open('/app/data/GPL570.annot.gz','rt') as af:
 for line in af:
  if line.startswith('ID\t'):
   a=pd.read_csv(af,sep='\t',names=line.rstrip().split('\t'),on_bad_lines='skip');break
print('m\n',m.to_string(index=False))
print('expression summary',e.stack().describe().to_string())
for gene in ['GLS','GFAP','SLC1A2','GLUL','AQP4','ALDH1L1','GRIN1','GRIA1']:
 probes=a[a['Gene symbol'].fillna('').str.split(' /// ').apply(lambda z: gene in z)].ID.astype(str).tolist()
 print('\nGENE',gene,'probes',probes)
 for p in probes:
  y=np.log2(e.loc[p].values.astype(float));X=sm.add_constant(m[['stage_code','apoe4']]);res=sm.OLS(y,X).fit()
  print(p,'mean',np.round(2**pd.Series(y).groupby(m.stage_code).mean().values,2),'log2means',np.round(pd.Series(y).groupby(m.stage_code).mean().values,3),'stage coef,p',res.params.stage_code,res.pvalues.stage_code,'BH?','cor GFAP later')
np.savez('/app/analysis/outputs/GSE29652_matrix.npz',values=e.values.astype('float32'),samples=e.columns,probes=e.index)
