import numpy as np,pandas as pd
rng=np.random.default_rng(1337)
def read(k):return pd.read_sas(k,format='xport')
a=[]
for year,s in zip([2007,2009,2011],['E.xpt','','G.xpt']):
 f=read('spirometry'+s).merge(read('asthma'+s),on='SEQN',validate='1:1');f['cycle']=year;a.append(f)
x=pd.concat(a,ignore_index=True);x['current']=(x.MCQ010==1)&(x.MCQ035==1);x['change']=x.SPXBFEV1-x.SPXNFEV1;x['ratio']=100*(x.SPXBFEV1/x.SPXBFVC-x.SPXNFEV1/x.SPXNFVC)
print(x[x.current].groupby('SPDBRONC').change.agg(['size','count']))
y=x[x.change.notna()];q=y[['SPXNQFV1','SPXBQFV1']].isin([b'A',b'B']).all(axis=1);z=y[q];c=z[z.current]
def summary(f):
 d=f.change.to_numpy();print(len(d),'mean pre post delta median positive >=200&12%',np.round([f.SPXNFEV1.mean(),f.SPXBFEV1.mean(),d.mean(),np.median(d),sum(d>0),sum((d>=200)&(d>=.12*f.SPXNFEV1))],2),'CI',np.round(np.percentile(rng.choice(d,(10000,len(d))).mean(1),[2.5,97.5]),2))
for label,f in [('all paired current',y[y.current]),('AB current',c),('attack',c[c.MCQ040==1]),('never',z[z.MCQ010==2]),*c.groupby('cycle')]:print(label);summary(f)
r=c[c[['SPXNQFVC','SPXBQFVC']].isin([b'A',b'B']).all(axis=1)].ratio;print('ratio',len(r),r.mean(),r.median(),sum(r>0));c[['SEQN','cycle','MCQ040','SPXNFEV1','SPXBFEV1','change','ratio']].to_csv('pairs.csv',index=False)
