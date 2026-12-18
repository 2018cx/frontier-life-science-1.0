import gzip, pandas as pd, numpy as np, re
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
p='/app/analysis/data/GSE76226/matrix.txt.gz'
meta_fields={}; probe=[]; data_rows=[]; inmat=False
with gzip.open(p,'rt') as f:
 for ln in f:
  if ln.startswith('!Sample_'):
   k,*v=ln.rstrip().split('\t'); meta_fields.setdefault(k[8:],[]).append([x.strip('"') for x in v])
  elif ln.startswith('"ID_REF"'):
   cols=[x.strip('"') for x in ln.rstrip().split('\t')]; inmat=True
  elif inmat:
   parts=ln.rstrip().split('\t')
   if parts[0].strip('"')=='210037_PM_s_at':
    probe=[float(x) for x in parts[1:]]
# flatten fields, last occurrence per key (all characteristics lists need parse by prefix)
n=len(meta_fields['geo_accession'][0])
meta=pd.DataFrame({'gsm':meta_fields['geo_accession'][0]})
for lab,vals in meta_fields.items():
 if lab!='geo_accession' and len(vals)==1 and len(vals[0])==n:
  meta[lab]=vals[0]
for vals in meta_fields.get('characteristics_ch1',[]):
 if len(vals)==1 and len(vals[0])==n: continue
 for i,row in enumerate(vals):
  if isinstance(row,str): # one numeric vector, not extra characteristics
   continue
# characteristics actually each list length 1 containing vector; reconstruct previous loop issue
meta=pd.DataFrame({'gsm':meta_fields['geo_accession'][0]})
for vals in meta_fields.get('characteristics_ch1',[]):
 if len(vals)==1 and len(vals[0])==n:
  meta['characteristics_ch1']=vals[0]
 else:
  arr=np.array(vals,dtype=object)
  # each characteristic line produced outer list len1; not reached
print('debug',len(meta),n,probe[:5])
# parse fields from source name and all characteristics by directly rereading
rawlines=[]
with gzip.open(p,'rt') as f:
 for ln in f:
  if ln.startswith('!Sample_characteristics_ch1'): rawlines.append([x.strip('"') for x in ln.rstrip().split('\t')[1:]])
meta=pd.DataFrame({'gsm':meta_fields['geo_accession'][0],'title':meta_fields['title'][0], 'source':meta_fields['source_name_ch1'][0], 'y':probe})
for a in rawlines:
 for i in range(n):
  k,v=a[i].split(': ',1)
  meta.loc[i,k]=v
meta['severity']=np.where(meta['diagnosis']=='severe_asthma',1,0)
print('samples',len(meta),'severity',meta.severity.value_counts().to_dict())
print('NOS2 summary by severity')
print(meta.groupby('diagnosis').y.agg(['count','mean','median','std']).round(3))
# unadjusted and adjusted linear model; male coded 1; oral steroid yes coded 1
import statsmodels.formula.api as smf
for form in ['y ~ severity','y ~ severity + C(gender) + age','y ~ severity + C(gender) + age + C(Q("oral corticosteroid use"))']:
 m=smf.ols(form.replace('C(Q("oral corticosteroid use"))','C(oralcorticosteroiduse)'),meta.rename(columns={'oral corticosteroid use':'oralcorticosteroiduse'})).fit()
 print(form,'beta',m.params['severity'],'se',m.bse['severity'],'p',m.pvalues['severity'],'n',int(m.nobs),'R2',m.rsquared)
a=meta.loc[meta.severity==0,'y']; b=meta.loc[meta.severity==1,'y']; z=mannwhitneyu(a,b)
print('Mann-Whitney severe vs moderate: delta median',b.median()-a.median(),'U',z.statistic,'p',z.pvalue)
print('NOS2 missing/NA',meta.y.isna().sum())
meta.to_csv('/app/analysis/data/GSE76226/nos2_samples.tsv',sep='\t',index=False)
