import json,math
import numpy as np
from scipy.stats import fisher_exact
out={}
for nct in ['NCT03624127','NCT03611751']:
 x=json.load(open(f'/app/analysis/raw/clinicaltrials_{nct}.json'))
 title=x['protocolSection']['identificationModule']['briefTitle']
 rows=[]
 for o in x['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']:
  if o.get('type')!='PRIMARY':continue
  groups={g['id']:g['title'] for g in o['groups']}
  den={c['groupId']:int(c['value']) for c in o['denoms'][0]['counts']}
  meas={m['groupId']:int(float(m['value'])) for m in o['classes'][0]['categories'][0]['measurements']}
  tr=next(k for k,v in groups.items() if 'BMS-986165' in v);pl=next(k for k,v in groups.items() if v=='Placebo')
  a,b=meas[tr],den[tr]-meas[tr];c,d=meas[pl],den[pl]-meas[pl]
  p1=a/(a+b);p0=c/(c+d);rd=p1-p0;se=math.sqrt(p1*(1-p1)/(a+b)+p0*(1-p0)/(c+d))
  rr=p1/p0;se_log_rr=math.sqrt((1-p1)/a+(1-p0)/c)
  orr=(a*d)/(b*c);se_log_or=math.sqrt(1/a+1/b+1/c+1/d)
  _,p=fisher_exact([[a,b],[c,d]])
  rows.append({'title':o['title'],'timeFrame':o['timeFrame'],'drug_events':a,'drug_n':a+b,'placebo_events':c,'placebo_n':c+d,
   'drug_risk':p1,'placebo_risk':p0,'risk_difference':rd,'risk_difference_95ci':[rd-1.96*se,rd+1.96*se],
   'risk_ratio':rr,'risk_ratio_95ci':[math.exp(math.log(rr)-1.96*se_log_rr),math.exp(math.log(rr)+1.96*se_log_rr)],
   'odds_ratio':orr,'odds_ratio_95ci':[math.exp(math.log(orr)-1.96*se_log_or),math.exp(math.log(orr)+1.96*se_log_or)],
   'fisher_two_sided_p':p,'posted_analysis':o.get('analyses',[])})
 out[nct]={'title':title,'primary_outcomes':rows}
json.dump(out,open('/app/analysis/results/psoriasis_trials_analysis.json','w'),indent=1)
print(json.dumps(out,indent=1))
