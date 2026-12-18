import json
for acc in ['NCT01451645','NCT00102440','NCT00174915']:
 d=json.load(open('/app/data/raw/ctg_'+acc+'.json'))
 r=d['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
 print('\n###',acc)
 print('DENOMS',json.dumps(d['resultsSection'].get('participantFlowModule'),indent=2)[:4000])
 for i,x in enumerate(r):
  if not any(w in x['title'].lower() for w in ['uric','urate','flare','tophus','tophi','attack']):continue
  print('\nINDEX',i,'TITLE',x['title'],'PARAM',x.get('paramType'),'DISP',x.get('dispersionType'),'UNIT',x.get('unitOfMeasure'),'TIME',x.get('timeFrame'))
  print('GROUPS',x.get('groups'))
  print('CLASSES',json.dumps(x.get('classes'),indent=2)[:1200])
  for v in x.get('classes',[]):
   for c in v.get('categories',[]):
    for m in c.get('measurements',[]):
     if any(z in str(m).lower() for z in ['allopurinol','placebo']): print(m)
  print('ANALYSES',json.dumps(x.get('analyses'),indent=2)[:2000])
