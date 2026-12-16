#!/usr/bin/env python3
import gzip,re,json
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm,statsmodels.formula.api as smf
base=Path('/app/analysis/downloads')
# Parse deposited sample metadata from SOFT
samples={}; cur=None
with gzip.open(base/'GSE150910_family.soft.gz','rt',errors='replace') as f:
 for line in f:
  if line.startswith('^SAMPLE = '): cur=line.strip().split(' = ',1)[1]; samples[cur]={}
  elif cur and line.startswith('!Sample_title = '): samples[cur]['sample']=line.strip().split(' = ',1)[1]
  elif cur and line.startswith('!Sample_characteristics_ch1 = '):
   val=line.strip().split(' = ',1)[1]
   if ': ' in val:
    k,v=val.split(': ',1);samples[cur][k.strip().lower().replace(' ','_')]=v.strip()
meta=pd.DataFrame(samples).T
# counts and median-of-ratios normalization
counts=pd.read_csv(base/'GSE150910_counts.csv.gz',index_col=0)
# duplicate symbols: aggregate, preserving the gene exactly when unique
counts=counts.groupby(level=0).sum()
assert 'TNIK' in counts.index
# DESeq-style median-of-ratios size factors from genes detected in every sample
x=counts.to_numpy(float); keep=(x>0).all(1)
logs=np.log(x[keep]); geom=logs.mean(1)
ratios=np.exp(logs-geom[:,None]); sf=np.median(ratios,axis=0)
# anchor scales arbitrarily; normalized log abundance + prior
norm=np.log2(x/sf[None,:]+1)
# sample metadata align
smp=[s['sample'] for s in samples.values()]
# count columns matching sample titles
idx={s:i for i,s in enumerate(counts.columns)}
sel=[idx[s] for s in smp]
M=norm[:,sel]; D=counts.to_numpy(float)[:,sel]
meta['Age']=pd.to_numeric(meta.get('age'),errors='coerce')
meta['Male']=meta.get('sex',pd.Series(index=meta.index)).map(lambda z:1 if str(z).lower()=='male' else (0 if str(z).lower()=='female' else np.nan))
meta['Smoked']=meta.get('ever_smoked').map(lambda z:1 if str(z).lower()=='yes' else (0 if str(z).lower()=='no' else np.nan))
meta['Race']=meta.get('race_(hispanic;1,_black;3,asian;4,_white;5,_other;6)')
meta['Diagnosis']=meta.get('diagnosis')
meta['Institution']=meta.get('institution')
meta['SampleType']=meta.get('sample_type')
meta['Batch']=meta.get('batch')
meta['TNIK_log2_norm']=M[list(counts.index).index('TNIK')]
meta['TNIK_log2_cpm']=np.log2(D[list(counts.index).index('TNIK')]+.5)-np.log2(D.sum(0)+1)+np.log2(1e6)
# activation and mesenchymal-abundance marker scores in log-normalized counts
act=['CTHRC1','POSTN','COMP','ASPN','SPP1','COL1A1','COL3A1','FN1','FAP','ACTA2']
mes=['PDGFRA','PDGFRB','DCN','LUM','GSN','COL1A2']
for name,genes in [('activation',act),('mesenchymal',mes)]:
 present=[g for g in genes if g in counts.index]
 z=np.vstack([(M[list(counts.index).index(g)]-M[list(counts.index).index(g)].mean())/M[list(counts.index).index(g)].std(ddof=1) for g in present]).mean(0)
 meta[name+'_score']=z; meta[name+'_genes']=','.join(present)
data=meta[meta.Diagnosis.isin(['ipf','control'])].copy()
data['IPF']=(data.Diagnosis=='ipf').astype(int)
# Missingness summary and supported categorical encoding
print('SAMPLES total by diagnosis:',meta.Diagnosis.value_counts().to_dict())
print('PRIMARY n:',len(data),'diagnosis:',data.Diagnosis.value_counts().to_dict())
print('age missing:',int(data.Age.isna().sum()),'sex:',data.Male.isna().sum(),'smoke:',data.Smoked.isna().sum(),'race missing/NR:',int(data.Race.isna().sum()))
print('institution x diagnosis\n',pd.crosstab(data.Institution,data.Diagnosis))
print('sample type x diagnosis\n',pd.crosstab(data.SampleType,data.Diagnosis))
# Omit rows with missing covariates; institution/sample type levels retained where both groups represented
vars=['TNIK_log2_norm','IPF','Age','Male','Smoked','C(race_info)','C(institution)','C(sample_type)']
# build explicit cleaned names because soft key names
race={'1':'hispanic','3':'black','4':'asian','5':'white','6':'other'}
data['race_info']=data.Race.map(race)
data['smoke']=data.Smoked
data['sex']=data.Male
data['institution']=data.Institution
# Put two one-patient institutional labels into one "Other" level so that a
# single patient cannot become its own fixed effect.
data['institution']=data['institution'].where(data['institution'].map(data['institution'].value_counts())>=10,'Other')
data['sample_type']=data.SampleType
model_data=data.dropna(subset=['TNIK_log2_norm','IPF','Age','sex','smoke','race_info','institution','sample_type']).copy()
formula='TNIK_log2_norm ~ IPF + Age + sex + smoke + C(race_info) + C(institution) + C(sample_type)'
fit=smf.ols(formula,model_data).fit(cov_type='HC3')
ci=fit.conf_int().loc['IPF']
print('PRIMARY controlled OLS log2 normalized abundance (IPF-vs-control):')
print(json.dumps({'n':int(fit.nobs),'log2coef':fit.params['IPF'],'se':fit.bse['IPF'],'CI95':[ci.iloc[0],ci.iloc[1]],'p':fit.pvalues['IPF'],'R2':fit.rsquared},indent=2))
# CPM sensitivity with same model
model_data['TNIK_log2_cpm']=data.loc[model_data.index,'TNIK_log2_cpm']
fit2=smf.ols(formula.replace('TNIK_log2_norm','TNIK_log2_cpm'),model_data).fit(cov_type='HC3');ci2=fit2.conf_int().loc['IPF']
print('SENSITIVITY library-size CPM model:',{'n':int(fit2.nobs),'coef':fit2.params['IPF'],'CI95':[ci2.iloc[0],ci2.iloc[1]],'p':fit2.pvalues['IPF']})
# raw count difference sensitivity: negative-binomial Poisson GLM (quasi-like robust)
fitp=smf.glm(formula.replace('TNIK_log2_norm','TNIK_log2_norm'),model_data).fit() # placeholder overwritten below
# D columns follow the metadata sample order, so use sample-title lookup rather
# than positions from the diagnosis-filtered table.
model_data['TNIK_count']=[counts.loc['TNIK',s] for s in model_data['sample']]
sf_by_sample=dict(zip(smp,sf[sel]))
model_data['log_size_factor']=np.log(model_data['sample'].map(sf_by_sample))
fitnb=smf.glm('TNIK_count ~ IPF + Age + sex + smoke + C(race_info) + C(institution) + C(sample_type)',model_data,family=sm.families.NegativeBinomial(alpha=.1)).fit(cov_type='HC3',offset=model_data.log_size_factor)
ci3=fitnb.conf_int().loc['IPF']
print('SENSITIVITY negative-binomial offset model:',{'coef_log':fitnb.params['IPF'],'fold':np.exp(fitnb.params['IPF']),'CI95_fold':list(np.exp(ci3)),'p':fitnb.pvalues['IPF']})
# Within non-CHP association of TNIK with activation score, controlling diagnosis plus demographics and abundance score
# standardize to interpretable per-SD; frozen score formula uses TNIK too in regression outcome only
for outcome in ['activation_score','mesenchymal_score']:
 df=data.dropna(subset=[outcome,'TNIK_log2_norm','Age','sex','smoke','race_info','institution','sample_type','mesenchymal_score' if outcome=='activation_score' else 'activation_score']).copy()
 df[outcome+'_scaled']=(df[outcome]-df[outcome].mean())/df[outcome].std(ddof=1)
 df['TNIK_scaled']=(df.TNIK_log2_norm-df.TNIK_log2_norm.mean())/df.TNIK_log2_norm.std(ddof=1)
 rhs='TNIK_scaled + IPF + Age + sex + smoke + C(race_info) + C(institution) + C(sample_type)'
 if outcome=='activation_score': rhs += ' + mesenchymal_score'
 ff=f'{outcome}_scaled ~ {rhs}'; ffit=smf.ols(ff,df).fit(cov_type='HC3');c=ffit.conf_int().loc['TNIK_scaled']
 print('PARTIAL',outcome,{'n':int(ffit.nobs),'beta_per_TNIK_SD':ffit.params['TNIK_scaled'],'CI95':list(c),'p':ffit.pvalues['TNIK_scaled']})
# save concise input-derived table for reproducibility
cols=['sample','Diagnosis','Age','Male','Smoked','Race','Institution','SampleType','TNIK_log2_norm','TNIK_log2_cpm','activation_score','mesenchymal_score']
data[cols].to_csv('/app/analysis/gse150910_analysis_table.csv',index=False)
