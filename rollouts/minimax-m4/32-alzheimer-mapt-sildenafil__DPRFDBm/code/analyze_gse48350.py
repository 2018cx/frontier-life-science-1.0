import os,gzip,re
from io import StringIO
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from geo_extract import clean
from geo_meta import sample_table
OUT='/app/analysis/tables'; os.makedirs(OUT,exist_ok=True)
meta=clean(sample_table('/app/data/raw/GSE48350_series_matrix.txt.gz'))
meta['is_AD']=meta['description'].str.contains('post-mortem tissue',case=False,na=False)
meta['donor']=np.where(meta.is_AD,meta['title'].str.extract(r'_AD_(\d+)')[0].fillna(pd.Series('AD'+meta.index.astype(str),index=meta.index)),meta['individual'].str.replace(', C','',regex=False).str.replace(', AA','',regex=False))
meta['region']=meta['brain_region'].str.replace('post-central gyrus','postcentral gyrus',regex=False)
meta['age']=pd.to_numeric(meta['age_(yrs)'],errors='coerce')
meta['braak']=meta['braak_stage'].map({'I':1,'II':2,'III':3,'IV':4,'V':5,'VI':6,'V-VI':5.5,'no info':np.nan,'':np.nan})
meta['mmse']=pd.to_numeric(meta['mmse'],errors='coerce')
meta.to_csv(f'{OUT}/GSE48350_metadata.tsv',sep='\t',index=False)
print('samples',meta.shape,'AD',meta.is_AD.sum(),'control',(~meta.is_AD).sum(),'donors',meta.donor.nunique())
print(meta.groupby(['is_AD','region']).agg(n=('gsm','size'),donors=('donor','nunique')).to_string())
# expression
p='/app/data/raw/GSE48350_series_matrix.txt.gz'
with gzip.open(p,'rt') as f: lines=f.readlines()
i=[j for j,l in enumerate(lines) if l.startswith('!series_matrix_table_begin')][0]; j=[j for j,l in enumerate(lines) if l.startswith('!series_matrix_table_end')][0]
expr=pd.read_csv(StringIO(''.join(lines[i+1:j])),sep='\t',index_col=0); expr.index=expr.index.astype(str); expr.columns=[c.strip('"') for c in expr.columns]; expr=expr.apply(pd.to_numeric,errors='coerce')
print('expr',expr.shape,'missing',expr.isna().sum().sum())
# annotation
with gzip.open('/app/data/raw/GPL570.annot.gz','rt') as f: alines=f.readlines()
i=[j for j,l in enumerate(alines) if l.startswith('!platform_table_begin')][0]; j=[j for j,l in enumerate(alines) if l.startswith('!platform_table_end')][0]
ann=pd.read_csv(StringIO(''.join(alines[i+1:j])),sep='\t',dtype=str)
ann=ann[ann['Gene symbol'].notna() & (ann['Gene symbol'].str.strip()!='')]
ann['ID']=ann['ID'].astype(str); ann['Gene symbol']=ann['Gene symbol'].str.strip()
# split multi-gene probes; retain symbols
ann=ann[ann.ID.isin(expr.index)]
rows=[]
for _,a in ann.iterrows():
 for s in a['Gene symbol'].split('///'):
  s=s.strip()
  if s: rows.append((a.ID,s))
mapdf=pd.DataFrame(rows,columns=['ID','symbol'])
# collapse probe values per symbol by mean
vals=expr.loc[mapdf.ID].copy(); vals['symbol']=mapdf.symbol.values
gene=vals.groupby('symbol').mean(numeric_only=True)
print('gene',gene.shape,'MAPT probes',mapdf[mapdf.symbol=='MAPT'].ID.tolist())
gene.to_csv(f'{OUT}/GSE48350_gene_matrix.tsv.gz',sep='\t',compression='gzip')
# donor-region means (some donors multiple regions)
sample=meta.set_index('gsm')
# align columns
gene=gene[sample.index]
# donor-region then donor average
long=gene.T.join(sample[['donor','region','is_AD','age','gender','braak','mmse']])
# donor-region collapse (one sample per donor-region mostly)
dr=long.groupby(['donor','region']).agg({**{g:'mean' for g in gene.index},'is_AD':'first','age':'first','gender':'first','braak':'first','mmse':'first'})
dr.to_csv(f'{OUT}/GSE48350_donor_region.tsv.gz',sep='\t',compression='gzip')
# donor average over regions
D=dr.groupby(level='donor').agg({**{g:'mean' for g in gene.index},'is_AD':'first','age':'first','gender':'first','braak':'mean','mmse':'mean'})
D.to_csv(f'{OUT}/GSE48350_donor_level.tsv.gz',sep='\t',compression='gzip')
G=['MAPT','MAP2','RBFOX3','SNAP25','SYT1','STMN2','NEFL','NEFM','SLC17A7','GAD1','PDE5A','PRKG1','GFAP','AIF1','C3','APOE','TREM2','DDIT3','ATF3','JUN','FOS','CASP3','BAX','SOD2','NQO1']
present=[g for g in G if g in D.columns]
print('present',present)
# AD vs control, region-specific donor-level, OLS adjusting age and sex
out=[]
for region in ['all','entorhinal cortex','hippocampus','postcentral gyrus','superior frontal gyrus']:
 x=D if region=='all' else dr.xs(region,level='region')
 x=x.reset_index()
 for g in present:
  z=x[['is_AD','age','gender',g]].dropna().copy()
  if z.is_AD.nunique()<2 or z[g].nunique()<2: continue
  z['sex_male']=(z.gender.str.lower()=='male').astype(int)
  X=sm.add_constant(z[['is_AD','age','sex_male']].astype(float)); y=z[g].astype(float)
  fit=sm.OLS(y,X).fit(cov_type='HC3')
  out.append({'region':region,'gene':g,'n':len(z),'n_AD':int(z.is_AD.sum()),'n_CTR':int((~z.is_AD).sum()),'beta_AD':fit.params['is_AD'],'se':fit.bse['is_AD'],'p':fit.pvalues['is_AD'],'mean_AD':z[z.is_AD][g].mean(),'mean_CTR':z[~z.is_AD][g].mean()})
res=pd.DataFrame(out); res['q']=np.nan
for r in res.region.unique():
 m=res.region==r; res.loc[m,'q']=multipletests(res.loc[m,'p'],method='fdr_bh')[1]
res.to_csv(f'{OUT}/GSE48350_AD_vs_control.tsv',sep='\t',index=False)
print('\nAD vs control selected'); print(res[res.gene.isin(['MAPT','RBFOX3','SNAP25','NEFL','GFAP','PDE5A','C3'])].to_string(index=False))
# Braak association among AD donors (all-region donor mean)
ad=D[D.is_AD].copy(); out=[]
for g in present:
 z=ad[['braak',g]].dropna()
 if len(z)<5: continue
 rho,p=stats.spearmanr(z.braak,z[g]); out.append({'gene':g,'n':len(z),'rho':rho,'p':p})
br=pd.DataFrame(out); br.to_csv(f'{OUT}/GSE48350_AD_braak_assoc.tsv',sep='\t',index=False)
print('\nBraak assoc AD'); print(br[br.gene.isin(['MAPT','RBFOX3','SNAP25','NEFL','GFAP','PDE5A','C3'])].to_string(index=False))
# all-gene AD vs control all-region donor-level OLS unadjusted for rank
rows=[]
for g in D.columns:
 if g in ['is_AD','age','gender','braak','mmse']: continue
 z=D[['is_AD',g]].dropna()
 if z.is_AD.nunique()<2 or z[g].nunique()<2: continue
 a=z[z.is_AD][g];b=z[~z.is_AD][g]
 t,p=stats.ttest_ind(a,b,equal_var=False); rows.append((g,a.mean()-b.mean(),t,p))
a=pd.DataFrame(rows,columns=['gene','diff','t','p']).sort_values('p'); a['q']=multipletests(a.p,method='fdr_bh')[1]; a.to_csv(f'{OUT}/GSE48350_allgene_AD_vs_control.tsv.gz',sep='\t',index=False,compression='gzip')
print('\nMAPT all-gene rank',a.reset_index(drop=True).index[a.reset_index(drop=True).gene=='MAPT'][0]+1,'of',len(a)); print(a[a.gene=='MAPT'].to_string(index=False))
