import json,math,csv
import numpy as np
from scipy import stats
rows=[];rng=np.random.default_rng(1207)
def entries(acc,idx,arms,title=None,time=None):
 d=json.load(open('/app/data/raw/ctg_'+acc+'.json'))
 o=d['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][idx]
 groups={g['id']:g['title'] for g in o['groups']}
 for cl in o['classes']:
  denominators=o['denoms'][cl.get('denomIdx',0)]['counts'] if o.get('denoms') else []
  denoms={v['groupId']:int(v['value']) for v in denominators}
  for c in cl.get('categories',[]):
   for m in c.get('measurements',[]):
    if m['groupId'] not in arms:continue
    r={'source':acc,'title':title or o['title'],'group':groups[m['groupId']],'group_id':m['groupId'],'time_frame':time or o['timeFrame'],'value':float(m['value']),'spread':float(m['spread']) if m.get('spread') is not None else None,'param':o.get('paramType'),'unit':o.get('unitOfMeasure'),'spread_type':o.get('dispersionType'),'denom':denoms.get(m['groupId'])}
    if c.get('title'):r['class']=c.get('title')
    if o.get('paramType')=='MEDIAN':r['IQR']=[float(m['lowerLimit']),float(m['upperLimit'])]
    rows.append(r)
    return
 raise ValueError(['not found',acc,idx,arms])
# Clinical endpoints. Do not insert descriptive dispersion between group-denominated records.
entries('NCT00174915',3,{'OG003'},'Serum urate percent change','28 weeks')
entries('NCT00174915',3,{'OG004'},'Serum urate percent change','28 weeks')
entries('NCT00102440',4,{'OG002'},'Serum urate percent change','28 weeks')
entries('NCT00102440',5,{'OG002'},'Serum urate percent change','52 weeks')
entries('NCT00102440',7,{'OG002'},'Primary tophus size percent change','28 weeks')
entries('NCT00102440',8,{'OG002'},'Primary tophus size percent change','52 weeks')
entries('NCT00102440',11,{'OG002'},'Total number of tophi change','52 weeks')
entries('NCT00102440',13,{'OG002'},'Percent subjects requiring treatment for gout flare','8–52 weeks')
entries('NCT00174915',9,{'OG003'},'Percent subjects requiring treatment for gout flare','8–28 weeks')
entries('NCT00174915',9,{'OG004'},'Percent subjects requiring treatment for gout flare','8–28 weeks')
entries('NCT00958438',0,{'OG000','OG001','OG002'},'Flares per participant during 16 weeks','16 weeks')
entries('NCT01451645',0,{'OG000','OG001'},'Flares per participant during 16 weeks','16 weeks')
entries('NCT02956278',1,{'OG000','OG001','OG002'},'Averaged percent urate change, sign unspecified in registry','0–24 h')
entries('NCT02279641',7,{'OG002'},'Allopurinol: peak serum urate % change','0–24 h in 22-day trial')
entries('NCT02279641',5,{'OG002'},'Excreted oxypurinol after 300 mg allopurinol','24 h')
rows_timer=[]
for gi in ['OG000','OG001','OG002']:
 entries('NCT00958438',0,{gi},'Flares per participant during 16 weeks','16 weeks')
for gi in ['OG000','OG001']:
 entries('NCT01451645',0,{gi},'Flares per participant during 16 weeks','16 weeks')
with open('/app/analysis/tables/clinical_effects.json','w') as f:json.dump(rows,f,indent=2)
for r in rows:
 if r['param']=='MEAN' and r['spread'] is not None:
  se=r['spread']/math.sqrt(r['denom']);ci=stats.t.interval(.95,r['denom']-1,loc=r['value'],scale=se)
  print('Mean CI',r['source'],r['group'],r.get('class'),'n',r['denom'],'mean',r['value'],'SD',r['spread'],'95CI',ci,flush=True)
def group_ci(a,b):
 se=math.sqrt(a['spread']**2/a['denom']+b['spread']**2/b['denom'])
 df=(a['spread']**2/a['denom']+b['spread']**2/b['denom'])**2/((a['spread']**2/a['denom'])**2/(a['denom']-1)+(b['spread']**2/b['denom'])**2/(b['denom']-1))
 d=a['value']-b['value'];ci=stats.t.interval(.95,df,loc=d,scale=se)
 p=2*stats.t.sf(abs(d/se),df)
 return {'contrast':a['group']+' versus '+b['group'],'n':[a['denom'],b['denom']],'difference':d,'CI':ci,'p':p}
print('Pertinent differences')
print(group_ci(rows[0],rows[1]),flush=True)
print(group_ci(rows[18],rows[19]),flush=True)
print(group_ci(rows[16],rows[17]),flush=True)
# Counts on percentage endpoints approximate percentages, not an exact patient record.
for arm,percent,n in [('allopurinol',22,268),('placebo',0,134)]:
 print('Target urate',arm,percent,'proportion',percent/100,'N',n)
for r in rows:
 print(r)
