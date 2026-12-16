import json
for f in ['t1','t2','t0']:
 for s in json.load(open(f))['studies']:
  p=s['protocolSection'];i=p['identificationModule']['nctId'];o=s['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'];
  if i not in ['NCT02402465','NCT01007253','NCT00972504','NCT02246166','NCT00618410']:continue
  print(i,p['designModule']['designInfo'],p['conditionsModule']);print([a['name'] for a in p['armsInterventionsModule']['interventions']]);
  for j,x in enumerate(o):
   print(j,x['title'][:70],x.get('paramType'),x.get('dispersionType'),x.get('unitOfMeasure'),len(x.get('classes',[])))
   if j==0:print([g['title'] for g in x['groups']]);
   if 'histamine' in x['title'].lower() or 'Individual Components' in x['title'] or 'Sneez' in x['title']:print(str(x['classes'])[:820])
