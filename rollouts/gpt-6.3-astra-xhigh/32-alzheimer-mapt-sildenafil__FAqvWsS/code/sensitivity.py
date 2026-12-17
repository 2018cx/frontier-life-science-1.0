from pathlib import Path
import os, numpy as np,pandas as pd,statsmodels.api as sm
from scipy.stats import spearmanr
os.chdir(Path(__file__).resolve().parent)
S=pd.read_csv('tables/SEA.csv').set_index('Donor ID');A=pd.read_csv('tables/ACT_TCx.csv');C=pd.read_excel('sea_cognitive_scores.xlsx')[['Donor ID','age_vis','MEM_E']].dropna().groupby(['Donor ID','age_vis'],as_index=False).MEM_E.mean()
print('Spearman sensitivities: SEA donor strata')
for c in ['lewy','late','micro','AD']:
 for f in [False,True]:
  x=S[(S[c]>0)==f];print(c,f,len(x),spearmanr(x.thal,x.at8))
for d,y in [(A,'cerad'),(S,'thal')]:
 print(y,'restricted below highest category',spearmanr(*d.loc[d[y]<d[y].max(),[y,'at8']].values.T));print('within dementia by stage',d[d.dem==1].groupby(y).at8.agg(['median','size']))
 if y=='cerad':print('non-AD label dementia only',spearmanr(*d.loc[d.other==1,[y,'at8']].values.T))
# Donor fixed effects: center age and memory within subject. Interactions with standardized rank or 0/1 donor features; use clustered sandwich.
for w in (10,99):
 d=pd.read_csv('tables/memory'+str(w)+'.csv').set_index('Donor ID');cols='at8 ageN male pmi source edu thal neu gfap iba lewy late micro'.split();z=d[cols].astype(float).copy()
 for c in z:
  if z[c].nunique()>2:
   r=z[c].rank();z[c]=(r-r.mean())/r.std()
 v=C.join(d[['ageN']],on='Donor ID',how='inner');v=v[(v.ageN-v.age_vis).between(0,w)].drop(columns='ageN').join(z,on='Donor ID');assert len(v)==d.nvis.sum();v['dt']=v.age_vis-v.groupby('Donor ID').age_vis.transform('mean');v['dy']=v.MEM_E-v.groupby('Donor ID').MEM_E.transform('mean');
 for k in (7,13):
  X=sm.add_constant(v[cols[:k]]).mul(v.dt,axis=0);r=sm.OLS(v.dy,X).fit(cov_type='cluster',cov_kwds={'groups':v['Donor ID']},use_t=True);print('years window',w,'ages',len(v),'donors',len(d),'slope modifiers',k,'annual MEM_E change per SD AT8 rank',r.params.at8,r.conf_int().loc['at8'].values,r.pvalues.at8)
# Normalize to neuronal marker panel, not a measure of cell number
n=pd.read_csv('tables/neuron_norm.csv');z=(n.MAPT/(n.SYT1*n.RBFOX3*n.SNAP25)**(1/3)).values.reshape(2,6);print('MAPT/geomean of SYT1 RBFOX3 SNAP25 rel. DMSO',z/z[:,[0]])
