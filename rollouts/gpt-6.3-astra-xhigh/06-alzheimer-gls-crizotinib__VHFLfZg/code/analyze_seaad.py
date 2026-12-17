import anndata as ad, numpy as np, pandas as pd
from pathlib import Path
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from scipy.stats import spearmanr
from scipy.stats import zscore
RAW=Path('analysis/raw');OUT=Path('analysis/tables');OUT.mkdir(parents=True,exist_ok=True)
stage_map={'Braak 0':0,'Braak I':1,'Braak II':2,'Braak III':3,'Braak IV':4,'Braak V':5,'Braak VI':6}
change_map={'Not AD':0,'Low':1,'Intermediate':2,'High':3}
markers=['GFAP','AQP4','C3','CHI3L1','SERPINA3','VIM']
genes=['GLS','GLS2','SLC1A2','SLC1A3','GLUL','SLC7A11','GRIN1','GRIN2A','GRIN2B','GJA1']+markers

def load_class(fname,label):
 a=ad.read_h5ad(RAW/fname,backed='r')
 vars=list(a.var_names); lookup={x:i for i,x in enumerate(vars)}
 take={g:lookup[g] for g in genes if g in lookup};print(label,'raw observations',a.shape,'selected features',list(take),flush=True)
 if 'GLS' not in take:raise ValueError('GLS absent')
 ordered=sorted(take.items(),key=lambda kv:kv[1])
 X=a.X[:,[i for _,i in ordered]]
 if hasattr(X,'toarray'):X=X.toarray()
 X=np.asarray(X)
 expr=pd.DataFrame(X,columns=[g for g,_ in ordered]);obs=a.obs.copy()
 obs=obs.reset_index(drop=False).rename(columns={'index':'obs_id'})
 # The archive describes this matrix as normalized UMI / 10k. Its nonnegative values
 # are on a linear count-per-10k scale, so we log2(x+1) after donor-level aggregation.
 for c in ['Number of nuclei','Age at Death','PMI','Brain pH']:
  if c in obs:obs[c]=pd.to_numeric(obs[c],errors='coerce')
 obs['Braak']=obs['Braak'].astype(str);obs['stage']=obs['Braak'].map(stage_map)
 obs['stage_cat']=obs['Overall AD neuropathological Change'].map(change_map)
 obs['donor']=obs['Donor ID'].astype(str);obs['region']=obs['Brain Region'].astype(str)
 dat=pd.concat([obs[['donor','region','stage','stage_cat','Age at Death','PMI','Brain pH','Sex','Number of nuclei','experiment_component_failed','Severely Affected Donor']].reset_index(drop=True),expr.reset_index(drop=True)],axis=1)
 # Weight each supertype pseudobulk by the cell number, then reduce to one biological donor-region sample.
 keys=['donor','region','stage','stage_cat','Age at Death','PMI','Brain pH','Sex','experiment_component_failed','Severely Affected Donor']
 for k in genes:
  if k in dat:dat[k+'_w']=dat[k]*dat['Number of nuclei']
 grouped=dat.groupby(keys,dropna=False,observed=True)
 sums=grouped[['Number of nuclei']+[g+'_w' for g in genes if g in dat]].sum().reset_index()
 for g in genes:
  col=g+'_w'
  if col in sums:
   sums[g]=sums[col]/sums['Number of nuclei']
   sums[g+'_log2']=np.log2(sums[g]+1)
 # Reactive marker score uses fixed six-gene panel, standardized within region before averaging.
 present=[g for g in markers if g in sums]
 sums['reactive_score']=np.nan
 for region,ix in sums.groupby('region').groups.items():
  z=sums.loc[ix,[g+'_log2' for g in present]].apply(lambda x:(x-x.mean())/x.std(ddof=1))
  sums.loc[ix,'reactive_score']=z.mean(axis=1)
 sums['stage_Braak']=sums['stage'].astype(float)
 sums['stage_AD']=sums['stage_cat'].astype(float)
 sums.to_csv(OUT/f'{label}_donor_region.csv',index=False)
 a.file.close();return sums

def fit(df,y,extra=''):
 cov='stage_Braak + Q("Age at Death") + Q("PMI") + Q("Brain pH") + C(Sex) + C(region)'
 if extra:cov=extra+' + '+cov
 x=df.dropna(subset=[y,'stage_Braak','Age at Death','PMI','Brain pH','Sex','region','donor']).copy()
 raw=smf.ols(f'Q("{y}") ~ {cov}',data=x);used=x.loc[raw.data.row_labels]
 m=raw.fit(cov_type='cluster',cov_kwds={'groups':used.donor})
 return {'cell_label':label,'feature':y,'effect':m.params.get('stage_Braak',np.nan),'se':m.bse.get('stage_Braak',np.nan),'p':m.pvalues.get('stage_Braak',np.nan),'n_donor_region':int(m.nobs),'donors':int(used.donor.nunique()),'r2':m.rsquared,'estimate_stage_term':'per Braak stage'}

results=[]
for fname,label in [('SEAAD_Astrocyte.h5ad','SEAAD_Astrocyte'),('SEAAD_L23-IT.h5ad','SEAAD_L23IT')]:
 d=load_class(fname,label)
 ys=[x for x in ['GLS','GLS2','SLC1A2','SLC1A3','GLUL','SLC7A11','GRIN1','GRIN2A','GRIN2B','GJA1','reactive_score'] if x in d]
 for y in ys:
  ymodel=y+'_log2' if y in genes else y
  try:results.append(fit(d,ymodel))
  except Exception as e:print('FIT_ERROR',label,y,e)
 if label=='SEAAD_Astrocyte':
  for y in markers:
   if y+'_log2' in d:
    try:results.append(fit(d,y+'_log2'))
    except Exception as e:print('FIT_ERROR',label,y,e)
  # within donor/region association GLS~reactivity, controlling Braak, age, sex, region, pH, PMI.
  try:
   y='GLS_log2'
   x=d.dropna(subset=[y,'stage_Braak','Age at Death','PMI','Brain pH','Sex','region','donor','reactive_score']).copy()
   raw=smf.ols(f'Q("{y}") ~ reactive_score + stage_Braak + Q("Age at Death") + Q("PMI") + Q("Brain pH") + C(Sex) + C(region)',data=x)
   used=x.loc[raw.data.row_labels]
   model=raw.fit(cov_type='cluster',cov_kwds={'groups':used.donor})
   results.append({'cell_label':label,'feature':'GLS_log2 ~ reactive_score','effect':model.params['reactive_score'],'se':model.bse['reactive_score'],'p':model.pvalues['reactive_score'],'n_donor_region':int(model.nobs),'donors':int(used.donor.nunique()),'r2':model.rsquared,'estimate_stage_term':'per SD reactive score'})
  except Exception as e:print('FIT_ERROR',label,'GLS ~ reactive',e)
  corr=spearmanr(d.GLS_log2,d.reactive_score,nan_policy='omit');print('Astro GLS-reactive unadjusted Spearman',corr,flush=True)
  # Sensitivity: drop experiment components flagged failed and very severe status set by archive.
  for name,sub in [('valid_component',d[~d.experiment_component_failed.fillna(False)]),('non_severe',d[d['Severely Affected Donor'].ne('Y')])]:
   for y in ['GLS_log2','reactive_score']:
    try:
     row=fit(sub,y);row['subset']=name;results.append(row)
    except Exception as e:print('FIT_ERROR',name,y,e)
  print('Astro Braak distribution',d.groupby('stage_Braak',observed=True).agg(n=('GLS','size'),donors=('donor','nunique'),GLS_log2=('GLS_log2','mean'),reactive=('reactive_score','mean')).to_string(),flush=True)
print('SEAAD stage results\n',pd.DataFrame(results).to_string(index=False),flush=True)
r=pd.DataFrame(results)
for _,idx in r.groupby('cell_label',sort=False).groups.items():
 r.loc[idx,'q_BH']=multipletests(r.loc[idx,'p'],method='fdr_bh')[1]
r.to_csv(OUT/'SEAAD_stage_gls.csv',index=False)
