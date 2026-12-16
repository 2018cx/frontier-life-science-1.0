import gzip,csv,json
import pandas as pd,numpy as np,statsmodels.api as sm
from scipy import stats
# annotation
rows=[]
with gzip.open('/app/analysis/GPL10558_annot.gz','rt') as f:
 for l in f:
  if l.startswith('ID\t'):
   cols=l.rstrip('\n').split('\t');break
 for l in f:
  p=l.rstrip('\n').split('\t')
  if len(p)>=len(cols):rows.append(p[:len(cols)])
ann=pd.DataFrame(rows,columns=cols);ann=ann[['ID','Gene symbol','Gene ID']]
# metadata
lines=gzip.open('/app/analysis/GSE132903_matrix.gz','rt').read().splitlines() # metadata included + enormous data? this loads 50MB okay
lines=[l for l in lines if l.startswith('!')]
def vals(prefix):
 for l in lines:
  if l.startswith(prefix):return next(csv.reader([l],delimiter='\t'))[1:]
gsms=vals('!Sample_geo_accession');titles=vals('!Sample_title')
meta={g:{'GSM':g,'title':t} for g,t in zip(gsms,titles)}
for l in lines:
 if l.startswith('!Sample_characteristics_ch1'):
  for g,x in zip(gsms,next(csv.reader([l],delimiter='\t'))[1:]):
   if ': ' in x:
    k,z=x.split(': ',1);meta[g][k]=z
m=pd.DataFrame(meta.values()).set_index('GSM')
# expression
expr=pd.read_csv('/app/analysis/GSE132903_matrix.gz',sep='\t',comment='!',skip_blank_lines=True,index_col=0)
expr=expr.apply(pd.to_numeric,errors='coerce')
# columns sample order; align
m=m.loc[expr.columns]
m['ad']=m['diagnosis'].map({'AD':1,'ND':0})
m['age_num']=pd.to_numeric(m['expired_age (years)'].astype(str).str.replace('+','',regex=False),errors='coerce')
m['sex_m']=m['Sex'].map({'male':1,'female':0})
# make gene score across probes: z each probe then mean
ann=ann.set_index('ID')
def gene_score(g):
 probes=ann.index[ann['Gene symbol'].astype(str).str.fullmatch(g,case=False,na=False)].intersection(expr.index)
 if len(probes)==0:return None,[]
 a=expr.loc[probes].T
 a=(a-a.mean())/a.std(ddof=1)
 return a.mean(axis=1).reindex(m.index),list(probes)
genes=['GLS','GLS2','GFAP','VIM','SERPINA3','CD44','CHI3L1','AQP4','ALDH1L1','SLC1A3','SLC1A2','GLUL','GRIN1','GRIN2B','GOT1','SNAP25','SYT1','AIF1','C1QA','TREM2','MBP','CLDN5']
probe_map={}
for g in genes:
 v,p=gene_score(g);probe_map[g]=p
 if v is not None:m[g]=v
scores={'astro_reactive':['GFAP','VIM','SERPINA3','CD44','CHI3L1'],'astro_core':['AQP4','ALDH1L1','SLC1A3'],'neuron':['SNAP25','SYT1','GRIN1','GRIN2B'],'glutamate_handling':['GLUL','SLC1A2','SLC1A3','GOT1'],'microglia':['AIF1','C1QA','TREM2'],'oligo':['MBP'],'vascular':['CLDN5']}
for s,gs in scores.items():
 use=[g for g in gs if g in m];m[s]=m[use].mean(axis=1) if use else np.nan
com=m[['ad','age_num','sex_m','GLS']].notna().all(axis=1)
def fit(y,cols):
 d=m.loc[com,[y]+cols].dropna();r=sm.OLS(d[y],sm.add_constant(d[cols])).fit(cov_type='HC3')
 return {'n':len(d),'r2':r.rsquared,'coef':r.params.to_dict(),'se':r.bse.to_dict(),'p':r.pvalues.to_dict(),'ci':{k:[r.conf_int().iloc[i,0],r.conf_int().iloc[i,1]] for i,k in enumerate(r.params.index)}}
def corr_pair(y,z,covs):
 covs=[c for c in covs if c not in (y,z)];d=m.loc[com,[y,z]+covs].dropna();a=d[y];b=d[z]
 raw_s=stats.spearmanr(a,b);raw_p=stats.pearsonr(a,b)
 Z=sm.add_constant(d[covs]);ra=sm.OLS(d[y],Z).fit().resid;rb=sm.OLS(d[z],Z).fit().resid
 ps=stats.spearmanr(ra,rb);pp=stats.pearsonr(ra,rb)
 return {'n':len(d),'raw_spearman_r':raw_s.statistic,'raw_spearman_p':raw_s.pvalue,'raw_pearson_r':raw_p.statistic,'raw_pearson_p':raw_p.pvalue,'partial_spearman_r':ps.statistic,'partial_spearman_p':ps.pvalue,'partial_pearson_r':pp.statistic,'partial_pearson_p':pp.pvalue}
out={'n_rows':len(m),'n_complete':int(com.sum()),'groups':m.loc[com,'diagnosis'].value_counts().to_dict(),'probe_map':probe_map,'GLS_original_probe_values':m.loc[com,'GLS'].describe().to_dict(),'model_ad_age_sex':fit('GLS',['ad','age_num','sex_m']),'model_plus_neuron':fit('GLS',['ad','age_num','sex_m','neuron']),'model_plus_neuron_astro':fit('GLS',['ad','age_num','sex_m','neuron','astro_core']),'model_plus_neuron_reactive':fit('GLS',['ad','age_num','sex_m','neuron','astro_core','astro_reactive'])}
out['corr']={}
for s in scores:out['corr'][s]={'unadjusted':corr_pair('GLS',s,[]),'adjusted_full':corr_pair('GLS',s,['ad','age_num','sex_m'])}
json.dump(out,open('/app/analysis/GSE132903_results.json','w'),indent=2)
print(json.dumps({k:out[k] for k in ['n_rows','n_complete','groups','probe_map','GLS_original_probe_values','model_ad_age_sex','model_plus_neuron','model_plus_neuron_astro','model_plus_neuron_reactive']},indent=2))
print('CORR')
for k,v in out['corr'].items():print(k,round(v['unadjusted']['raw_spearman_r'],3),v['unadjusted']['raw_spearman_p'],'adj',round(v['adjusted_full']['partial_spearman_r'],3),v['adjusted_full']['partial_spearman_p'])
