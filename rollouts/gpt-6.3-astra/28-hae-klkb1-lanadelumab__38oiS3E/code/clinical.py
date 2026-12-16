import json,numpy as np
from scipy.stats import t
for k in ['04030598','05139810','02586805']:
 j=json.load(open(k));o=j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'];print(k,o[0]['timeFrame']);
 for i in ([0,6,5] if k=='04030598' else [0]):
  x=o[i]
  for c in x['classes']:
   m=c['categories'][0]['measurements'];n=np.array([int(y['value']) for y in c.get('denoms',x['denoms'])[0]['counts']]);v=np.array([float(y['value']) for y in m]);print(i,c.get('title',''),n,v,'ratios',np.round(v[1:]/v[0],4))
   if k=='04030598':
    w=np.array([float(y['spread']) for y in m[:2]])**2/n[:2];df=w.sum()**2/(w**2/(n[:2]-1)).sum();d=v[1]-v[0];print('diff and Welch CI',round(d,3),np.round(d+t.ppf([.025,.975],df)*w.sum()**.5,3))
   else:print([(a['lowerLimit'],a['upperLimit']) for a in m])
