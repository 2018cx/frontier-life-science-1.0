import json
for f in ['trials','trials3','ulcer','ph']:
 try:d=json.load(open('analysis/'+f))
 except:continue
 for x in d['studies']:
  id=x['protocolSection']['identificationModule']['nctId']; a=x['resultsSection'].get('outcomeMeasuresModule',{}).get('outcomeMeasures',[{}])[0];g=[b['title'] for b in a.get('groups',[])]
  if f=='trials' or 'omeprazole' in str(g).lower() and ('placebo' in str(g).lower() or 'ph' in a['title'].lower()):print(id,a.get('title','')[:45],str(g)[:180])
