import json,math,numpy as np
from scipy.stats import t,fisher_exact
from statsmodels.stats.proportion import confint_proportions_2indep
P='/app/data/raw/'
def outcomes(n):return json.load(open(P+n))['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
def extract(n,i,j=0):
 o=outcomes(n)[i];c=o['classes'][j]; d=c.get('denoms',o['denoms']); ds={v['groupId']:int(v['value']) for v in d[0]['counts']}; xs={v['groupId']:v for v in c['categories'][0]['measurements']};return o,c,ds,xs
def binary(n,i,a,b,j=0,typ='pct',den=None):
 o,c,ds,xs=extract(n,i,j); ns=den or [ds[a],ds[b]]; vals=[float(xs[k]['value']) for k in [a,b]]; possibilities=[]
 for nn,val in zip(ns,vals):
  if typ=='count':poss=[int(val)]
  else:
   p,dig=(val,0) if typ=='pct' else (val*100,1)
   poss=[x for x in range(nn+1) if abs(100*x/nn-p)<=.5*10**-dig+1e-7]
  possibilities.append(poss)
 print(n,i,c.get('title'),o['timeFrame'],'published',vals,'n',ns,'possible exact events',possibilities)
 for x in possibilities[0]:
  for y in possibilities[1]:
   lo,hi=confint_proportions_2indep(x,ns[0],y,ns[1],method='newcomb',compare='diff');p=fisher_exact([[x,ns[0]-x],[y,ns[1]-y]]).pvalue
   print('RD, 95% Newcombe limits (points), Fisher p',*[round(100*k,2) for k in [x/ns[0]-y/ns[1],lo,hi]],f'{p:.5g}')
def means(n,i,a,b):
 o,c,ds,xs=extract(n,i); ns=[ds[a],ds[b]];x,y=[float(xs[g]['value']) for g in [a,b]]; vx,vy=[float(xs[g]['spread'])**2/(ds[g] if o['dispersionType']=='Standard Deviation' else 1) for g in [a,b]]; se=math.sqrt(vx+vy); dof=(vx+vy)**2/(vx**2/(ns[0]-1)+vy**2/(ns[1]-1));g=t.ppf(.975,dof)*se
 print(n,i,o['timeFrame'],'means',x,y,'n',ns,'diff 95% Welch',*[round(v,3) for v in [x-y,x-y-g,x-y+g]])
A,B,C,D,E=[f'OG{i:03d}' for i in range(5)]
binary('NCT00174915',0,D,E);means('NCT00174915',3,D,E);binary('NCT00174915',9,D,E)
means('NCT00174915',3,A,E)
for g in [A,B]:binary('NCT00325195',0,g,C,typ='count');binary('NCT00325195',1,g,C)
binary('NCT00325195',2,A,C,j=0,den=[85,43]);binary('NCT00325195',2,A,C,j=1,den=[69,43])
means('NCT01988402',0,A,B);means('NCT01988402',3,A,B);means('NCT01451645',0,B,A)
for i in [1,2]:
 o,c,ds,xs=extract('NCT02956278',i);print('single dose',o['title'],o['timeFrame'],[(g,ds[g],v['value'],v.get('spread')) for g,v in xs.items()]);m=np.average([float(v['value']) for v in xs.values()],weights=[ds[g] for g in xs]);print('pooled mean',m)
for i in [1,2,7,11,12]:
 o,c,ds,xs=extract('NCT00175019',i);print('extension',i,o['title'],xs.get(C),ds.get(C))
for i,g in [(5,D),(5,E)]:
 o,c,ds,xs=extract('NCT00174915',i); print('allopurinol trial tophus',o['timeFrame'],g,xs[g],ds[g]);
for j in range(3):
 o,c,ds,xs=extract('NCT04772313',3,j);print('DECT',c['title'],ds[A],xs[A]);
