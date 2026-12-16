import pandas as pd,numpy as np,json
import statsmodels.api as sm
from statsmodels.stats import multitest
from scipy import stats
x=pd.read_csv('/app/analysis/gse125583_selected.csv')
x['age_num']=pd.to_numeric(x['age'].astype(str).str.replace('+','',regex=False),errors='coerce')
x['sex_m']=x['Sex'].map({'M':1,'F':0})
bm={'0':0,'I':1,'II':2,'III':3,'IV':4,'V':5,'VI':6}
x['braak_num']=x['braak.score'].map(bm)
# Expression log2 nRPKM; pseudocount avoids log(0)
genes=[c[:-6] for c in x if c.endswith('_nRPKM')]
for g in genes:x['log_'+g]=np.log2(x[g+'_nRPKM'].clip(lower=0)+0.1)
scores={
'astro_reactive':['GFAP','VIM','SERPINA3','CD44','CHI3L1'],
'astro_core':['AQP4','ALDH1L1','SLC1A3'],
'neuron':['SNAP25','SYT1','GRIN1','GRIN2B'],
'glutamate_receptors':['GRIN1','GRIN2B'],
'glutamate_handling':['GLUL','SLC1A2','SLC1A3','GOT1'],
'microglia':['AIF1','C1QA'],
'oligo':['MBP'],'vascular':['CLDN5']}
com=x['age_num'].notna()&x['sex_m'].notna()&x['braak_num'].notna()
for s,gs in scores.items():
 zs=[]
 for g in gs:
  col='log_'+g
  if col in x:zs.append((x[col]-x[col].mean())/x[col].std())
 x[s]=np.mean(zs,axis=0) if zs else np.nan
out={'n_rows':len(x),'n_complete':int(com.sum()),'braak_counts':x['braak_num'].value_counts().sort_index().to_dict(),'score_genes':scores}
# OLS with HC3
def fit(y,cols,df=x,complete=None):
 m=complete if complete is not None else pd.Series(True,index=df.index)
 d=df.loc[m,[y]+cols].dropna()
 X=sm.add_constant(d[cols]);r=sm.OLS(d[y],X).fit(cov_type='HC3')
 return {'n':len(d),'r2':r.rsquared,'coef':{k:r.params[k] for k in r.params.index},'se':{k:r.bse[k] for k in r.params.index},'p':{k:r.pvalues[k] for k in r.params.index},'ci':{k:[r.conf_int().loc[k,0],r.conf_int().loc[k,1]] for k in r.params.index}}
base=['braak_num','age_num','sex_m']
for name,cols in [('braak_age_sex',base),('plus_neuron',base+['neuron']),('plus_neuron_astrocore',base+['neuron','astro_core']),('plus_reactive',base+['neuron','astro_core','astro_reactive'])]:
 out['GLS_'+name]=fit('log_GLS',cols,x,com)
# Stage trend of marker scores
for s in scores:out['stage_'+s]=fit(s,['braak_num','age_num','sex_m'],x,com)
# correlations and partial correlations, after residualizing specified covariates
def corr_pair(y,z,covs):
 covs=list(dict.fromkeys([c for c in covs if c not in (y,z)]))
 d=x.loc[com,[y,z]+covs].dropna();v=d[y].values;w=d[z].values
 rawp=stats.pearsonr(v,w);raws=stats.spearmanr(v,w)
 if covs:
  Z=sm.add_constant(d[covs]);rv=sm.OLS(d[y],Z).fit().resid;rw=sm.OLS(d[z],Z).fit().resid
  pp=stats.pearsonr(rv,rw);sp=stats.spearmanr(rv,rw)
 else:pp=rawp;sp=raws
 return {'n':len(d),'raw_pearson_r':rawp.statistic,'raw_pearson_p':rawp.pvalue,'raw_spearman_r':raws.statistic,'raw_spearman_p':raws.pvalue,'partial_pearson_r':pp.statistic,'partial_pearson_p':pp.pvalue,'partial_spearman_r':sp.statistic,'partial_spearman_p':sp.pvalue}
out['GLS_correlations']={}
for s in ['astro_reactive','astro_core','neuron','glutamate_receptors','glutamate_handling','microglia','oligo','vascular']:
 out['GLS_correlations'][s]={'unadjusted':corr_pair('log_GLS',s,[]),'adjusted_braak_age_sex':corr_pair('log_GLS',s,base),'adjusted_full':corr_pair('log_GLS',s,base+['neuron','astro_core'])}
for g in genes:
 if g not in ['GLS']:
  out['GLS_correlations']['gene_'+g]=corr_pair('log_GLS','log_'+g,[])
with open('/app/analysis/disease_results.json','w') as f:json.dump(out,f,indent=2)
print(json.dumps({k:out[k] for k in ['n_rows','n_complete','braak_counts','GLS_braak_age_sex','GLS_plus_neuron','GLS_plus_neuron_astrocore','GLS_plus_reactive']},indent=2))
print('GLS CORRELATIONS')
for k,v in out['GLS_correlations'].items():
 if 'unadjusted' not in v:continue
 print(k,v['unadjusted']['raw_spearman_r'],v['unadjusted']['raw_spearman_p'],'adj',v['adjusted_braak_age_sex']['partial_spearman_r'],v['adjusted_braak_age_sex']['partial_spearman_p'])
