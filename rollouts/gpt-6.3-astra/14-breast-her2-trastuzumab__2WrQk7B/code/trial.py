import gzip,csv,pandas as pd,numpy as np,scipy.stats as st,statsmodels.formula.api as sm
from statsmodels.stats.proportion import confint_proportions_2indep as ci
rows=[]
for r in csv.reader(gzip.open('noah.gz','rt'),delimiter='\t'):
 if not r:continue
 if r[0]=='!Series_overall_design':print(r[1])
 if r[0]=='!Sample_geo_accession':ids=r[1:]
 if r[0]=='!Sample_characteristics_ch1':rows.append(r[1:])
 if r[0]=='ID_REF':assert r[1:]==ids;d=pd.DataFrame([dict(v.split(': ',1) for v in x if ': ' in v) for x in zip(*rows)],index=ids)
 if r[0] in ['210930_s_at','216836_s_at','234354_x_at']:d[r[0]]=np.array(r[1:],float)
print(d.groupby(['arm','her2','treatment','pcr'],dropna=False).size());print(len(d),d.patid.nunique());print(d.filter(regex='ct$').astype(float).describe());print('unique center and patient',d[['centerid','patid']].drop_duplicates().shape);d['ct']=d['bgus.ct'].astype(float).replace(0,np.nan)-d['her2.ct'].astype(float).replace(0,np.nan);d['rna']=d[['210930_s_at','216836_s_at']].mean(axis=1);print(d.groupby('arm')[['ct','rna']].median());print(d[['ct','rna','210930_s_at','216836_s_at','234354_x_at']].corr(method='spearman'))
d.to_csv('trial.csv');d=d[d.her2=='HER2+'].copy();d['t']=d.arm.str.endswith(' H').astype(int);d['y']=d.pcr.map({'pCR':1,'RD':0});d['erpos']=(d.er=='ER+').astype(int)
def compare(x):
 a,b=x.groupby('t').y.agg(['sum','count']).values;print(a,b,'diff',b[0]/b[1]-a[0]/a[1],ci(*b,*a,method='newcomb',compare='diff'),st.fisher_exact([[b[0],b[1]-b[0]],[a[0],a[1]-a[0]]]))
compare(d)
for name in ['rna','ct','210930_s_at','216836_s_at','234354_x_at']:
 d['z']=(d[name]-d[name].mean())/d[name].std();print(name,d[name].median());
 for formula in ['y~t*z','y~t*z+erpos+t:erpos']:
  m=sm.logit(formula,d).fit(disp=False);print(formula,m.nobs,np.exp(m.params['t:z']),np.exp(m.conf_int().loc['t:z'].values),m.pvalues['t:z'])
 if name in ('rna','ct'):
  for k,x in d.dropna(subset=[name]).groupby(d[name]>d[name].median()):print(k);compare(x)
