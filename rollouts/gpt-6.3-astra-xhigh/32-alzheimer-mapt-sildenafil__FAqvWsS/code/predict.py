# Study-to-study discrimination of CERAD 3 (frequent plaques). Fixed logistic penalty, cohort-relative ranks; no outcome calibration on test.
from pathlib import Path
import os,numpy as np,pandas as pd
from scipy.special import expit
from scipy.stats import rankdata
os.chdir(Path(__file__).resolve().parent)
cols='ageN male dem gfap iba syn tdp at8'.split();d=[pd.read_csv('tables/'+f+'.csv').dropna(subset=cols+['cerad']).reset_index(drop=True) for f in ['ACT_TCx','SEA']];rng=np.random.default_rng(245)
X=[a[cols].to_numpy() for a in d];Y=[(a.cerad.values==3).astype(float) for a in d];grp=[np.where(d[0].control_set.values==c)[0] for c in d[0].control_set.unique()]
def transform(a):
 z=rankdata(a,axis=0);return (z-z.mean(axis=0))/np.maximum(z.std(axis=0),1e-8)
def pred(x,y,t):
 x=np.column_stack([np.ones(len(x)),x]);b=np.zeros(x.shape[1]);pen=np.eye(len(b));pen[0,0]=0
 for i in range(20):
  p=expit(x@b);db=np.linalg.solve(x.T@(x*(p*(1-p))[:,None])+pen,x.T@(y-p)-pen@b);b+=db
  if np.max(abs(db))<1e-8:break
 return t@b[1:]+b[0]
def auc(y,p):
 a=p[y==1,None]-p[None,y==0];return (np.sign(a).mean()+1)/2
def calc(it):
 sel=[np.concatenate([grp[i] for i in rng.integers(len(grp),size=len(grp))]),rng.integers(len(d[1]),size=len(d[1]))] if it else [np.arange(len(a)) for a in d];x=[transform(a[s]) for a,s in zip(X,sel)];y=[a[s] for a,s in zip(Y,sel)];o=[]
 for i,j in [(0,1),(1,0)]:
  b=pred(x[i][:,:-1],y[i],x[j][:,:-1]);p=pred(x[i],y[i],x[j]);a=auc(y[j],b);c=auc(y[j],p);o.extend([a,c,c-a,auc(y[j],x[j][:,-1])]);
  if not it:
   print('test cohort',j,'n events',len(y[j]),sum(y[j]));pd.DataFrame({'id':d[j]['Donor ID'],'truth':y[j],'base':b,'add_AT8':p}).to_csv('tables/test'+str(j)+'.csv',index=False)
 return o
res=np.array([calc(i) for i in range(3001)]);np.save('tables/aucboot.npy',res);print('rows ACT->SEA, SEA->ACT; order base, AT8 added, diff, AT8 alone; cols point lo hi');print(np.column_stack([res[0],np.quantile(res[1:],[.025,.975],axis=0).T]))
