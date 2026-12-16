import zipfile,pandas as pd,numpy as np
z=zipfile.ZipFile('flo.zip')
def df(i):return pd.read_csv(z.open(f'Flores-Tamez_dataset_package/dataset_Figure_{i}.csv'),header=None,low_memory=False)
from scipy.stats import t,ttest_ind
import statsmodels.api as sm
def interaction(gs):
 means=np.array([x.mean() for x in gs]);v=np.array([x.var(ddof=1)/len(x) for x in gs]);se=np.sqrt(v.sum());dof=v.sum()**2/sum(a**2/(len(x)-1) for a,x in zip(v,gs));est=means@[-1,1,1,-1];print('means',means,'WT minus SA response',est,'95%',est+t.ppf([.025,.975],dof)*se,'p',2*t.sf(abs(est/se),dof))
for panel,i,start in [('1A',1,0),('3C',3,0),('3E',3,7),('3F',3,12)]:
 a=df(i).iloc[3:,start:start+(6 if panel=='3C' else 4)].astype(float);print(panel,a.count().values,a.mean().values)
a=df(4)
for j in [32,57]:
 gs=[a.iloc[3:,j+k:j+l].astype(float).to_numpy() for k,l in [(0,8),(8,15),(15,23)]];print(j,[(x.shape,np.isnan(x).sum(),np.nanmean(x,axis=1)) for x in gs]);
 gs=[x[:,np.isfinite(x).all(0)] for x in gs]
 for i,x in enumerate(gs):
  y=np.trapezoid(1-x,axis=0)/5;print('average deficit',i,y.mean(),y.std(ddof=1),ttest_ind(y,np.trapezoid(1-gs[0],axis=0)/5,equal_var=False))
a=df(6);gs=[]
for i,j in [(1,13),(13,22),(24,32),(32,39)]:
 x=a.iloc[5:,i:j].astype(float).T.groupby(a.iloc[3,i:j].ffill()).mean();print(i,j,len(x),x.mean().values);gs.append(x.values)
for k in [0,4,5]:interaction([x[:,k] for x in gs])
interaction([x[:,4:].mean(1) for x in gs]);interaction([np.trapezoid(x,[10,20,40,60,80,100],axis=1)/90 for x in gs]);
for j in [40,49]:
 x=a.iloc[4:9,j:j+8].astype(float).to_numpy();print(j,x.mean(0));interaction(list((x[:,1::2]-x[:,::2]).T));interaction(list(x[:,1::2].T));H=np.repeat([0,1,0,1],5);W=np.repeat([1,1,0,0],5);m=sm.OLS(x[:,1::2].T.ravel(),np.column_stack([np.ones(20),W,H,W*H,x[:,::2].T.ravel()])).fit(cov_type='HC3');print('baseline adjusted',m.params[3],m.conf_int()[3]);
x=pd.read_excel('react.xlsx',sheet_name='Table 5',header=None).dropna(how='all').iloc[3:,2:8].astype(float);print('aorta',x.shape,x.mean().values,(x.values[:,::3]>x.values[:,1::3]).sum(0))
