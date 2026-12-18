import json
D=json.load(open('/app/data/raw/ctg_NCT00819585.json'))
for arm in D['protocolSection']['armsInterventionsModule']['armGroups']:
 print(arm['label'],arm['description'][:650])
for i,o in enumerate(D['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']):
 if i not in [1,2,5]:continue
 print('\nINDEX',i,o['title'],o.get('denoms'))
 print('GROUPS',o['groups'])
 for c in o['classes']:
  print('CLASS',c.get('title'))
  for c2 in c['categories']:
   print(c2.get('title'),c2['measurements'])
 print('ANALYSES',o.get('analyses'))
