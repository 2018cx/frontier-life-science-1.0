import json

def outcomes(nct, needles):
 j=json.load(open('/app/data/'+nct+'.json'))
 for o in j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']:
  if any(n.lower() in o['title'].lower() for n in needles):
   print('\n',nct,o['title'],'TIME',o.get('timeFrame'))
   groups={g['id']:g['title'] for g in o.get('groups',[])}
   for gid,t in groups.items():print('GROUP',gid,t)
   for c in o.get('classes',[]):
    print('CLASS',c.get('title'))
    for cat in c.get('categories',[]):
     print('CATEGORY',cat.get('title'))
     for m in cat.get('measurements',[]):print('MEASURE',m.get('groupId'),m.get('value'),m.get('spread'),m.get('unitOfMeasure'))

outcomes('NCT02956278',['Percent Change Uric Acid','Oxypurinol AUC'])
outcomes('NCT00819585',['Percentage of Participants With Gout Flare at Different Time Points'])
outcomes('NCT00174915',['Percent Change From Baseline in Serum Urate Levels at Week 28','Requiring Treatment for a Gout Flare Between Weeks 8 and 28','Percent Change in Primary Tophus Size at Week 28'])
