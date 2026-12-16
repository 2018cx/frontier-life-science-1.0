import pandas as pd,numpy as np,statsmodels.formula.api as sm
d=pd.read_csv('swabs.csv',index_col=0);x=pd.read_csv('nose.gz',sep=' ',index_col=0);z=x.loc[(x>0).all(axis=1)];print('complete genes',len(z));sf=z.div(np.exp(np.log(z).mean(axis=1)),axis=0).median();d['alt']=np.log2(x.loc['AAK1']/sf+.5)
for data in [d,d.dropna(subset=['age'])]:
 print(pd.crosstab(data.batch,data.status).query('neg>0'));m=data[data.batch.isin(['C','R','T'])];print(m.groupby(['batch','status'])[['AAK1','alt']].mean())
for g in ['AAK1','alt','ISG15','RPLP0']:
 for drop in ['none','C','R','T']:
  a=d[d.batch.isin(['C','R','T']) & (d.batch!=drop)];fit=sm.ols(g+'~pos+C(batch)',a).fit(cov_type='HC3');print(g,drop,len(a),fit.params.pos,fit.conf_int().loc['pos'].values)
a=pd.read_csv('counts.gz',sep='\t',index_col=0);y=np.log2(a.div(a.sum())*1e6+.5);print(y.loc[['AAK1','ISG15'],y.columns.str.startswith('Series15_')].T);print('NHBE diff',y.iloc[:,3:6].mean(axis=1).loc[['AAK1','ISG15']]-y.iloc[:,:3].mean(axis=1).loc[['AAK1','ISG15']])
