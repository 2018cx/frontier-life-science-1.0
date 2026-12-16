import pandas as pd,statsmodels.formula.api as sm,numpy as np
x=pd.read_csv('150910.csv');x=x[x.diagnosis!='chp'].copy();x['ipf']=(x.diagnosis=='ipf').astype(int);x['src']=x['sample type']
for d in [x,x[x.institution!='LTRC']]:
 m=sm.ols('TNIK~ipf+age+C(Sex)+C(ever_smoked)+C(institution)+C(src)+C(batch)',d).fit(cov_type='HC3',use_t=True);print(m.nobs,m.params.ipf,m.conf_int().loc['ipf'],m.pvalues.ipf)
for id in ['14550','6480']:
 d=pd.read_csv('47460.'+id+'.csv');d=d[d['ild subtype']=='2-UIP/IPF'].rename(columns={'smoker?':'smoke','%predicted dlco':'DLCO','%predicted fvc (pre-bd)':'FVC'});
 for k in ['FVC','DLCO']:
  m=sm.ols(k+'~TNIK+age+C(Sex)+C(smoke)+DCN+EPCAM+PECAM1+PTPRC',d).fit(cov_type='HC3',use_t=True);print(id,k,m.nobs,m.params.TNIK,m.conf_int().loc['TNIK'],m.pvalues.TNIK)
