#!/usr/bin/env python3
import gzip,re,json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr
import statsmodels.formula.api as smf
base=Path('/app/analysis/downloads')
# Metadata: each characteristics row has field:value in columns.
rows={}
with open(base/'GSE32537_metadata.tsv') as f:
 for line in f:
  if line.startswith('!Sample_geo_accession'):
   vals=[x.strip('"') for x in line.rstrip().split('\t')[1:]]
   for x in vals: rows.setdefault(x,{})
  elif line.startswith('!Sample_characteristics_ch1'):
   vals=[x.strip('"') for x in line.rstrip().split('\t')[1:]]
   for gsm,v in zip(list(rows),vals):
    if ': ' in v:
     k,val=v.split(': ',1);rows[gsm][k.lower()]=val
  elif line.startswith('!series_matrix_table_begin'):break
meta=pd.DataFrame.from_dict(rows,orient='index')
# GPL6244 annotation, select probes whose exact gene symbol is TNIK
probes=[]
with gzip.open(base/'GPL6244.annot.gz','rt',errors='replace') as f:
 for line in f:
  a=line.rstrip().split('\t')
  if len(a)>2 and a[2]=='TNIK':probes.append((a[0],a[1]))
print('TNIK probes/symbol:',probes)
# Series matrix normalized expression block
expr=pd.read_csv(base/'GSE32537_series_matrix.txt.gz',sep='\t',comment='!',index_col=0)
expr.index=expr.index.astype(str)
probe=[p[0] for p in probes if p[0] in expr.index]
assert probe, 'TNIK probe missing from matrix'
# If multiple probes, use median standardized probe value.
z=[]
for p in probe:
 v=expr.loc[p].astype(float);z.append((v-v.mean())/v.std(ddof=1))
meta['TNIK_norm']=np.mean(z,axis=0)
# Clinical numeric conversion
meta['FVC']=pd.to_numeric(meta.get('fvc pre-bronchodilator % predicted'),errors='coerce')
meta['DLCO']=pd.to_numeric(meta.get('dlco % predicted'),errors='coerce')
meta['SGRQ']=pd.to_numeric(meta.get("st. george's total score"),errors='coerce')
meta['Age']=pd.to_numeric(meta.get('age'),errors='coerce')
meta['PackYears']=pd.to_numeric(meta.get('pack years'),errors='coerce')
meta['Male']=(meta.get('gender').str.lower()=='male').astype(int)
meta['EverSmoke']=(~meta.get('smoking status').fillna('').str.lower().isin(['nonsmoker','never','non-smoker'])).astype(int)
meta['Diagnosis']=meta.get('final diagnosis')
print('diagnosis counts:',meta.Diagnosis.value_counts(dropna=False).to_dict())
print('all severity ranges:',{x:[float(meta[x].min()),float(meta[x].max()),int(meta[x].notna().sum())] for x in ['FVC','DLCO','SGRQ']})
# Independent case-control comparison. Controls and IPF come entirely from
# different repositories in this cohort (printed here), so source cannot be
# adjusted and this comparison is supporting rather than definitive.
cc=meta[meta.Diagnosis.isin(['IPF/UIP','control'])].copy()
cc['IPF']=(cc.Diagnosis=='IPF/UIP').astype(int)
cc=cc.dropna(subset=['TNIK_norm','IPF','Age','Male','EverSmoke','PackYears'])
fitcc=smf.ols('TNIK_norm ~ IPF + Age + Male + EverSmoke + PackYears',cc).fit(cov_type='HC3')
cicc=fitcc.conf_int().loc['IPF']
print('CASE_CONTROL controlled OLS:',json.dumps({'n':len(cc),'IPF':int(cc.IPF.sum()),'control':int((1-cc.IPF).sum()),'coef_SD_per_IPF':fitcc.params['IPF'],'CI95':list(cicc),'robust_p':fitcc.pvalues['IPF'],'repository_by_diagnosis':pd.crosstab(meta.repository,meta.Diagnosis).to_dict()},default=float))
ipf=meta[meta.Diagnosis.str.contains('IPF',case=False,na=False)].copy()
print('IPF-like diagnosis:',ipf.Diagnosis.value_counts().to_dict(),'n',len(ipf))
for y in ['FVC','DLCO','SGRQ']:
 d=ipf.dropna(subset=[y,'TNIK_norm','Age','Male','EverSmoke','PackYears']).copy()
 rho=spearmanr(d.TNIK_norm,d[y])
 f=f'{y} ~ TNIK_norm + Age + Male + EverSmoke + PackYears'
 fit=smf.ols(f,d).fit(cov_type='HC3');ci=fit.conf_int().loc['TNIK_norm']
 print('SEVERITY',y,json.dumps({'n_outcome_available':int(ipf[y].notna().sum()),'n_complete_model':len(d),'spearman_rho':rho.statistic,'spearman_p':rho.pvalue,'adjusted_beta_per_TNIK_SD':fit.params['TNIK_norm'],'CI95':list(ci),'robust_p':fit.pvalues['TNIK_norm']},default=float))
cols=['Diagnosis','Age','Male','EverSmoke','PackYears','FVC','DLCO','SGRQ','TNIK_norm']
ipf[cols].to_csv('/app/analysis/gse32537_ipf_analysis_table.csv')
