from pathlib import Path
import json,re
import numpy as np
from scipy.stats import fisher_exact
from scipy.stats.contingency import relative_risk
from scipy.optimize import brentq
from math import sqrt
P=Path('/app/data/raw')
def record(id):return json.loads((P/(id+'.json')).read_text())
def outcome(j,txt):return next(m for m in j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'] if txt in m['title'])
def group(m):
 ids=[g['id'] for g in m['groups']]; den={g['groupId']:int(g['value']) for g in m['denoms'][0]['counts']}; names={g['id']:g['title'] for g in m['groups']};
 return ids,den,names

def values(cl):return {g['groupId']:float(g['value']) for g in cl['categories'][0]['measurements']}
def wilson(x,n):
 p=x/n; z=1.959963984540054; d=1+z*z/n; c=(p+z*z/(2*n))/d; h=z/d*sqrt(p*(1-p)/n+z*z/(4*n*n));return c-h,c+h

def calc(a,n,b,m):
 p,q=a/n,b/m;lo,hi=wilson(a,n);l2,h2=wilson(b,m); diff=p-q
 rd=(diff,diff-((p-lo)**2+(h2-q)**2)**.5,diff+((hi-p)**2+(q-l2)**2)**.5); rr=relative_risk(a,n,b,m);f=fisher_exact([[a,n-a],[b,m-b]]);print('test',a,n,b,m,'percent',round(100*p,3),round(100*q,3),'RD pp [95% CI]',[round(100*x,3) for x in rd],'RR [95% CI]',round(rr.relative_risk,3),*[round(x,3) for x in rr.confidence_interval()],'Fisher p',f.pvalue);

def show(j,m,on,off,kind='count',which=None):
 ids,den,names=group(m); print(j['protocolSection']['identificationModule']['nctId'],m['title'],j['protocolSection']['designModule']['designInfo'],'groups',names,'denominators',den)
 a,b=[next(k for k in ids if x==names[k]) for x in (on,off)]; c=[values(v) for v in m['classes'] if which is None or v.get('title') in which]; x,y=(sum(v[k] for v in c) for k in [a,b]);
 if kind=='percent':
  opts=[[i for i in range(den[k]+1) if round(i/den[k]*100,1)==pct] for k,pct in ((a,x),(b,y))];print('integer compatible with rounding',opts); assert all(len(z)==1 for z in opts);x,y=[z[0] for z in opts];
 calc(int(x),den[a],int(y),den[b]);return int(x),den[a],int(y),den[b]

j=record('NCT01994889'); m=outcome(j,'Stabilized Transthyretin'); a,n,b,mden=show(j,m,'Tafamidis','Placebo','percent'); jfull=record('NCT01994889-baseline') if (P/'NCT01994889-baseline.json').exists() else j; flow=jfull.get('resultsSection',{}).get('participantFlowModule',j['resultsSection'].get('participantFlowModule',{})); print('flow groups',flow.get('groups'),'first period first milestone',flow.get('periods',[{}])[0].get('milestones',[None])[0]);
print('Missing-outcome extreme bounds vs clinically analyzed denominators');
_0,clinicalden,_2,controlclinicalden=show(j,next(x for x in j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'] if x['title']=='All-Cause Mortality'),'Tafamidis','Placebo',which={'Deaths (all causes)','Heart transplants','Cardiac Mechanical Assist Devices'});
print('RD bounds if all missing preserve extremes',100*(a/clinicalden-(b+controlclinicalden-mden)/controlclinicalden),100*((a+clinicalden-n)/clinicalden-b/controlclinicalden));
for m in jfull['resultsSection'].get('baselineCharacteristicsModule',{}).get('measures',[]):
 if re.search('age|genotype',m['title'],re.I): print('baseline',m['title'],m.get('units'),m.get('classes'));
j=record('NCT00694161'); m=outcome(j,'Tetramer) at Week 6'); print('assay definition',m['description'],'denoms',m['denoms'],'values',m['classes']);
j=record('NCT04153149');
for m in [x for x in j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'] if 'Composite Endpoint' in x['title']]:show(j,m,'DB Period: Vutrisiran','DB Period: Placebo');
for n in ['NCT01960348','NCT03997383']:
 p=P/(n+'.json');
 if p.exists():
  j=record(n)
  for m in j['resultsSection'].get('outcomeMeasuresModule',{}).get('outcomeMeasures',[]):
   if 'Serum Transthyretin' in m['title']:print(n,m['title'],m.get('groups'),m.get('classes'))
p=P/'Vutrisiran_trials.json'
if p.exists():
 study=next(j for j in json.loads(p.read_text())['studies'] if j['protocolSection']['identificationModule']['nctId']=='NCT03759379')
 m=outcome(study,'Percent Reduction in Serum Transthyretin'); print('Orthogonal TTR reduction',m['title'],m.get('description'),m.get('timeFrame'),m.get('paramType'),group(m),[values(c) for c in m['classes']]);
