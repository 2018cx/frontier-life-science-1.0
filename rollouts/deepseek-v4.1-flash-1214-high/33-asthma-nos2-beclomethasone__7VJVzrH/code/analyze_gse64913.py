import gzip,pandas as pd,numpy as np
p='/app/analysis/data/GSE64913/matrix.txt.gz'
acc=[]; chars=[]; value=[]; inmat=False; cols=None
with gzip.open(p,'rt') as f:
 for ln in f:
  if ln.startswith('!Sample_geo_accession'):acc=[x.strip('"') for x in ln.rstrip().split('\t')[1:]]
  if ln.startswith('!Sample_characteristics_ch1'):chars.append([x.strip('"') for x in ln.rstrip().split('\t')[1:]])
  if ln.startswith('"ID_REF"'):cols=[x.strip('"') for x in ln.rstrip().split('\t')[1:]];inmat=True
  elif inmat and ln.startswith('"210037_s_at"'):value=[float(x) for x in ln.rstrip().split('\t')[1:]];break
meta=pd.DataFrame({'gsm':acc})
for a in chars:
 for i,z in enumerate(a):
  if ': ' in z:
   k,v=z.split(': ',1);meta.loc[i,k]=v
meta['y']=value
print(meta.groupby(['diagnosis','cell type']).size())
print(meta.groupby(['diagnosis','cell type']).y.agg(['count','mean','median','std']).round(3))
import statsmodels.formula.api as smf
meta['female']=(meta['Sex']=='F').astype(int);meta['age']=pd.to_numeric(meta['age']);meta['date']=pd.to_datetime(meta['date of hybridization']);meta['above_floor']=meta.y>2.31
# central healthy vs asthma only; then all regions with diagnosis and cell type
for subset_name in ['central','all']:
 d=meta[meta['cell type'].str.contains('Central')] if subset_name=='central' else meta
 formula='y ~ C(diagnosis) + age + female + C(date)' if subset_name=='central' else 'y ~ C(diagnosis) + C(celltype) + age + female + C(date)'
 m=smf.ols(formula.replace('C(Q("cell type"))','C(celltype)'),d.rename(columns={'cell type':'celltype'})).fit()
 # print diagnosis coefs
 print('\n',subset_name,'n',int(m.nobs))
 for k in m.params.index:
  if k.startswith('C(diagnosis)'):print(k,m.params[k],m.pvalues[k])
 from scipy.stats import mannwhitneyu
 if any(d.diagnosis.str.startswith('Severe')):
  a=d[d.diagnosis=='Healthy'].y;b=d[d.diagnosis.str.startswith('Severe')].y;z=mannwhitneyu(b,a);print('asthma v healthy delta median',b.median()-a.median(),'p',z.pvalue)
meta.to_csv('/app/analysis/data/GSE64913/nos2_samples.tsv',sep='\t',index=False)
