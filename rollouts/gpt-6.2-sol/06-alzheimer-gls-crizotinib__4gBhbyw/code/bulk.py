import csv,gzip,pathlib,re,sys
import pandas as pd,numpy as np,statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from scipy.stats import spearmanr
raw=pathlib.Path('data/raw'); tab=pathlib.Path('analysis/tables')
sets={'Reactive':['GFAP','VIM','SERPINA3','CHI3L1','C3','CD44'],'AstroIdentity':['ALDH1L1','AQP4','SLC1A3','SOX9'],'Neuronal':['RBFOX3','SNAP25','SYT1','MAP2'],'Immune':['AIF1','P2RY12','CX3CR1','CSF1R'],'Uptake':['SLC1A2','SLC1A3','GLUL'],'NMDA':['GRIN1','GRIN2A','GRIN2B'],'Vesicular':['SLC17A7','SLC17A6']}
def read_geo(file):
 with gzip.open(file,'rt',encoding='utf8',errors='replace') as f:
  meta={}
  for ln in f:
   if ln.startswith('!series_matrix_table_begin'):break
   if ln.startswith('!Sample_'):
    key,*vals=next(csv.reader([ln],delimiter='\t')); 
    if key.startswith('!Sample_characteristics') and all(': ' in v for v in vals):
     a=vals[0].split(': ',1)[0].lower().replace(' ','_');
     if all(v.split(': ',1)[0].lower().replace(' ','_')==a for v in vals): meta[a]=[v.split(': ',1)[1] for v in vals]
    elif key in ('!Sample_geo_accession','!Sample_title','!Sample_source_name_ch1'):meta[key]=vals
  dat=pd.read_csv(f,sep='\t',index_col=0,comment='!',low_memory=False)
 m=pd.DataFrame(meta).set_index('!Sample_geo_accession').reindex(dat.columns)
 return m,dat

def probe_map(fn,symname):
 out={}
 with open(raw/fn,encoding='utf8',errors='replace') as f:
  for ln in f:
   if ln.startswith('!platform_table_begin'):break
  head=next(f).strip().split('\t'); isym=head.index(symname)
  for ln in f:
   if ln.startswith('!platform_table_end'):break
   fields=ln.rstrip('\r\n').split('\t'); sym=fields[isym] if len(fields)>isym else ''
   if re.fullmatch('[A-Z0-9][A-Z0-9_.-]*',sym):out[fields[0]]=sym
 return pd.Series(out,name='symbol')

def gene_data(x,mp):
 y=x.join(mp).dropna(subset=['symbol']); means=y.drop(columns='symbol').median(axis=1)
 # Highest typical intensity per symbol, selected without case or stage labels.
 y=y.loc[means.sort_values(ascending=False).index].drop_duplicates('symbol')
 return y.set_index('symbol').T

def module(x, genes):
 a=x.reindex(columns=genes).dropna(axis=1,how='all'); return ((a-a.mean())/a.std()).mean(axis=1)

def print_fit(label,m,formula,term,cluster=None):
 fit=smf.ols(formula,m)
 r=fit.fit(cov_type='HC3' if not cluster else 'cluster',cov_kwds=None if not cluster else {'groups':m.loc[fit.data.row_labels,cluster]}); ci=r.conf_int().loc[term]
 print(f'{label}: N={int(r.nobs)} b={r.params[term]:.5f} 95%CI=[{ci[0]:.5f},{ci[1]:.5f}] p={r.pvalues[term]:.5g}',flush=True)
 return r

def vector(m,g,covars,term):
 import patsy
 X=patsy.dmatrix(covars,m,return_type='dataframe'); g=g.loc[X.index].dropna(axis=1); a=X.to_numpy(); y=g.to_numpy(); ix=X.columns.get_loc(term)
 pinv=np.linalg.pinv(a); b=pinv@y; e=y-a@b; h=(a*pinv.T).sum(1); se=np.sqrt((pinv[ix,:,None]**2*(e/(1-h[:,None]))**2).sum(0)); return pd.Series(b[ix]/se,index=g.columns)

if __name__=='__main__':
 which=sys.argv[1]; fn,platform,sym={'1297':('gse1297.gz','gpl96.soft','Gene Symbol'),'118':('ad118.gz','gpl10558.soft','Symbol')}[which]; m,x=read_geo(raw/fn); mp=probe_map(platform,sym); print(which,m.columns.tolist(),m.shape,x.shape,'GLS probes',x.index.intersection(mp[mp=='GLS'].index).tolist()); print('input quantiles',np.nanquantile(x.iloc[:,:4], [0,.25,.5,.99,1]));
 if which=='1297':
  x=np.log2(x.clip(lower=1));
  for a in ['braak','age','pmi','nft']:m[a]=pd.to_numeric(m[a],errors='coerce')
  print(m.groupby('group').size(),m.braak.value_counts().sort_index()); groups=[('CA1',m.index)]; term='braak'; cov='braak + age + C(sex) + pmi'; extra='np.log1p(nft) + age + C(sex) + pmi'
 else:
  m['age']=pd.to_numeric(m.age,errors='coerce'); m['stage']=m.disease_state.str.lower().map({'control':0,'asymad':1,'ad':2}); print(m.groupby(['tissue','disease_state']).size(),m.individual.nunique(),m.groupby(['tissue','individual']).size().value_counts());
  assert m.stage.notna().all(),m.disease_state.unique(); groups=[(t,d.index) for t,d in m.groupby('tissue')]; term='stage'; cov='stage + age + C(gender)'; extra='C(stage,Treatment(0)) + age + C(gender)'
 g=gene_data(x,mp); print('mapped genes',len(g.columns));
 for region,ids in groups:
  a=m.loc[ids].copy(); y=g.loc[ids];
  if which=='118':
   # Average repeated arrays from the same donor and region before fitting.
   ids=a.individual
   y=y.groupby(ids).mean(); a=a.groupby('individual').first()
  a['GLS']=y.GLS
  for s,v in sets.items():a[s]=module(y,v)
  print(region,'n per stratum',a[term].value_counts().to_dict(),'GLS summaries',a.groupby(term).GLS.agg(['mean','std']).round(4).to_dict(),flush=True)
  print_fit(region+' GLS trend',a,'GLS ~ '+cov,term)
  for b in (['np.log1p(nft)'] if which=='1297' else ['C(stage, Treatment(0))[T.1]','C(stage, Treatment(0))[T.2]']):print_fit(region+' GLS alternative',a,'GLS ~ '+extra,b)
  if a[['AstroIdentity','Neuronal','Immune']].notna().all().all():print_fit(region+' GLS with cell-marker proxies',a,'GLS ~ '+cov+' + AstroIdentity + Neuronal + Immune',term)
  p=[]
  for s in ('Reactive','Uptake','NMDA','Vesicular'):
   r=print_fit(region+' '+s+' vs GLS',a,s+' ~ GLS + '+cov,'GLS'); p.append(r.pvalues['GLS'])
   print_fit(region+' '+s+' vs GLS with proxies',a,s+' ~ GLS + '+cov+' + AstroIdentity + Neuronal + Immune','GLS')
  print(region,'BH within 4 unadjusted-for-composition modules',multipletests(p,method='fdr_bh')[1]);
  if which=='1297':
   sig=vector(a,y,'C(group, Treatment("Control")) + age + C(sex) + pmi','C(group, Treatment("Control"))[T.Severe]')
  else:sig=vector(a,y,extra,'C(stage, Treatment(0))[T.2]')
  sig.rename('t').to_csv(tab/f'sig{which}_{region}.tsv',sep='\t'); a.to_csv(tab/f'meta{which}_{region}.tsv',sep='\t')
