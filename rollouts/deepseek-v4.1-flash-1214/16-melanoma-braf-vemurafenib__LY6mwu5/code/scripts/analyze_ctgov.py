import json
from scipy.stats import fisher_exact
d=json.load(open('/app/analysis/data/NCT01006980.json'))
p=d['protocolSection']; info=p['designModule']['designInfo']; elig=p['eligibilityModule']['eligibilityCriteria']
print('NCT01006980 allocation',info['allocation'],'phase',p['designModule']['phases'],'masking',info['maskingInfo']['masking'])
print('eligibility BRAF lines:',[x.strip() for x in elig.splitlines() if 'BRAF' in x.upper() or 'V600' in x.upper()])
outcomes=d['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
o=next(x for x in outcomes if x['title'].startswith('Participants With a Best Overall Response'))
groups={g['id']:g['title'] for g in o['groups']}; den={x['groupId']:int(x['value']) for x in o['denoms'][0]['counts']}
resp={}
for c in o['classes']:
 if c['title']=='Responders':
  for m in c['categories'][0]['measurements']:resp[m['groupId']]=int(m['value'])
order=list(den)
print('population:',o['populationDescription'])
vals=[]
for gid in order:
 print(groups[gid],'responders',resp[gid],'analyzed',den[gid],f'rate={resp[gid]/den[gid]:.6f}');vals.append((resp[gid],den[gid]-resp[gid]))
OR,pval=fisher_exact([list(vals[0]),list(vals[1])])
print('vemurafenib vs dacarbazine risk difference',resp[order[0]]/den[order[0]]-resp[order[1]]/den[order[1]],'odds ratio',OR,'two-sided Fisher p',pval)
