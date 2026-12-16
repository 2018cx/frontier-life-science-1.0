import gzip,csv,io,re
import pandas as pd, numpy as np
from scipy import stats
p='/app/data/raw/GSE43696_series_matrix.txt.gz'
meta={}
with gzip.open(p,'rt') as f:
 for line in f:
  if line.startswith('!Sample_'):
   k,v=line.rstrip('\n').split('\t',1)
   meta.setdefault(k,[]).extend(next(csv.reader([v],delimiter='\t',quotechar='"')))
  if line.startswith('!series_matrix_table_begin'): break
# parse expression table
with gzip.open(p,'rt') as f:
 for line in f:
  if line.startswith('!series_matrix_table_begin'): break
 expr=pd.read_csv(f,sep='\t',index_col=0)
# annotations
with gzip.open('/app/data/raw/GPL6480.annot.gz','rt',errors='replace') as f:
 for line in f:
  if line.startswith('!platform_table_begin'): break
 ann=pd.read_csv(f,sep='\t',dtype=str)
ann=ann.set_index('ID')
rows=ann[ann['Gene symbol'].fillna('').str.upper().eq('NOS2')]
print('NOS2 probes',rows[['Gene symbol','Gene ID','Gene title']].to_string())
print('expr shape',expr.shape)
print('meta keys',[(x,len(v)) for x,v in meta.items() if x in ['!Sample_geo_accession','!Sample_title','!Sample_characteristics_ch1']])
state=[s.split(':',1)[-1].strip() for s in meta['!Sample_characteristics_ch1'] if s.startswith('disease state:')]
print(pd.Series(state).value_counts().to_string())
vals=expr.loc[expr.index.intersection(rows.index)]
print('val shape',vals.shape)
# each probes compare groups
for probe,row in vals.iterrows():
 print('\nprobe',probe)
 for group in ['Control','Moderate Asthma','Severe Asthma']:
  a=row[np.array(state)==group].astype(float)
  print(group,len(a),'mean',a.mean(),'median',a.median(),'sd',a.std())
 for group in ['Moderate Asthma','Severe Asthma']:
  a=row[np.array(state)==group].astype(float); b=row[np.array(state)=='Control'].astype(float)
  print(group,'vs control Welch',stats.ttest_ind(a,b,equal_var=False),'MW',stats.mannwhitneyu(a,b,alternative='two-sided'))
 # severity ordered ordinal spearman with groups (control 0 moderate 1 severe 2)
 scores=np.array([{'Control':0,'Moderate Asthma':1,'Severe Asthma':2}[x] for x in state])
 print('severity spearman',stats.spearmanr(scores,row.astype(float)))
# Covariate-adjusted OLS for group effects, controlling age and sex from sample metadata
from statsmodels.formula.api import ols
char=meta['!Sample_characteristics_ch1']
bykind={}
for item in char:
 k,v=item.split(':',1); bykind.setdefault(k.strip(),[]).append(v.strip())
md=pd.DataFrame({'state':state,'age':pd.to_numeric(bykind['age']),'sex':bykind['gender']})
md['expression']=vals.iloc[0].astype(float).to_numpy()
fit=ols('expression ~ C(state, Treatment(reference="Control")) + age + C(sex)',md).fit(cov_type='HC3')
print('\nAdjusted OLS HC3:')
print(fit.summary())
print('adjusted state coefficients')
for term in fit.params.index:
 if 'state' in term: print(term,fit.params[term],fit.pvalues[term])
