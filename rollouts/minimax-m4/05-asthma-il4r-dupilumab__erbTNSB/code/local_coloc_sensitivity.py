import numpy as np,pandas as pd
from scipy.special import logsumexp
from pathlib import Path
O=Path('/app/analysis/tables');M=pd.read_csv(O/'IL4R_asthma_eQTLGen_harmonized.csv')
cases=56087;controls=428511;s=cases/(cases+controls);sdY=np.sqrt(s*(1-s))
def labf(beta,se,prior):
 V=se**2;r=prior**2/(prior**2+V);return .5*(np.log1p(-r)+r*(beta/se)**2)
def ld(a,b):return a+np.log1p(-np.exp(b-a)) if b<=a else -np.inf
def coloc(l1,l2,p1=1e-4,p2=1e-4,p12=1e-5):
 lh=np.array([0,np.log(p1)+logsumexp(l1),np.log(p2)+logsumexp(l2),np.log(p1)+np.log(p2)+ld(logsumexp(l1)+logsumexp(l2),logsumexp(l1+l2)),np.log(p12)+logsumexp(l1+l2)])
 return np.exp(lh-logsumexp(lh))
rows=[]
for center in ['rs7184464','rs1110470','rs3785356','rs3024664']:
 c=M.loc[M.variant_id==center,'base_pair_location'].iloc[0]
 for w in [50000,100000,250000]:
  x=M[M.base_pair_location.between(c-w,c+w)]
  l1=labf(x.eqtl_beta.values,x.eqtl_se.values,.15);l2=labf(x.beta.values,x.standard_error.values,.15*sdY)
  pp=coloc(l1,l2)
  rows.append({'center':center,'window_kb':w/1000,'n_variants':len(x),'eQTL_top':x.loc[x.Pvalue.idxmin(),'variant_id'],'asthma_top':x.loc[x.p_value.idxmin(),'variant_id'],'PP_H3':pp[3],'PP_H4':pp[4]})
out=pd.DataFrame(rows);out.to_csv(O/'IL4R_local_window_coloc_sensitivity.csv',index=False);print(out.to_string(index=False))
