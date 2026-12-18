import csv,json,math
from pathlib import Path

def normal_ci(prop,n):
 # Robert Newcombe score interval without continuity correction, 95%
 import scipy.stats
 z=scipy.stats.norm.ppf(.975)
 center=2*n*prop+z*z
 den=2*(n+z*z)
 half=math.sqrt(z*z*(prop*(1-prop)/n+z*z/(4*n*n)))
 return (center/den-half*z/den,center/den+half*z/den)
rows=[]
D=json.load(open('/app/data/raw/ctg_NCT00174915.json'))
for i,x in enumerate(D['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']):
 if not any(z in x['title'].lower() for z in ['uric','urate','flare','tophi','tophus']):continue
 groups={g['id']:g['title'] for g in x['groups']}
 denoms={z['units']:{v['groupId']:v['value'] for v in z['counts']} for z in x.get('denoms',[])}
 printed=False
 for cl in x.get('classes',[]):
  for category in cl.get('categories',[]):
   for m in category.get('measurements',[]):
    if m.get('groupId') in ('OG003','OG004'):
     rows.append({'source':'NCT00174915','index':i,'title':x['title'],'time_frame':x.get('timeFrame'),'arm':groups.get(m.get('groupId')),'param':x.get('paramType'),'dispersion':x.get('dispersionType'),'unit':x.get('unitOfMeasure'),'denoms':denoms,'category':category.get('title'),**m})
D=json.load(open('/app/data/raw/ctg_NCT00102440.json'))
for i,x in enumerate(D['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']):
 if not any(z in x['title'].lower() for z in ['uric','urate','flare','tophi','tophus']):continue
 groups={g['id']:g['title'] for g in x['groups']}; denoms={z['units']:{v['groupId']:v['value'] for v in z['counts']} for z in x.get('denoms',[])}
 for cl in x.get('classes',[]):
  for category in cl.get('categories',[]):
   for m in category.get('measurements',[]):
    if m.get('groupId')=='OG002':
     rows.append({'source':'NCT00102440','index':i,'title':x['title'],'time_frame':x.get('timeFrame'),'arm':groups.get(m.get('groupId')),'param':x.get('paramType'),'dispersion':x.get('dispersionType'),'unit':x.get('unitOfMeasure'),'denoms':denoms,'category':category.get('title'),**m})
with open('/app/analysis/tables/allopurinol_trial_effects.json','w') as f:json.dump(rows,f,indent=2)
with open('/app/analysis/tables/allopurinol_trial_effects.txt','w') as f:
 for r in rows: print(r,file=f)
for r in rows:print(r['source'],r['index'],r['arm'],r['title'],r.get('time_frame'),r.get('value'),r.get('spread'),r.get('denoms'))
# Basic descriptive contrasts and exact-ish tests from aggregate counts
D=json.load(open('/app/data/raw/ctg_NCT00174915.json'))
x=[x for x in D['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'] if 'at least' not in x['title'].lower() and 'Last Three' in x['title']][0]
print('SOURCE P',x['analyses'][-1])
# Two-sided independent t for reported mean urate \% change. Aggregated n and SD; Welch 95 CI.
x=D['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][3]
print('INDEX3',x)
