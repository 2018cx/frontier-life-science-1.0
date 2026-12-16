import json
for d in json.load(open('trials'))['studies']:
 t=d['protocolSection']['identificationModule']['nctId'];m=d.get('resultsSection',{}).get('outcomeMeasuresModule',{}).get('outcomeMeasures',[])
 if t in 'NCT00174915 NCT00102440 NCT02956278 NCT01988402 NCT00829829 NCT01654276' or any('xanthine' in x['title'].lower() for x in m):
  json.dump(d,open(t+'.json','w'));print(t,[(i,x['title'][:78]) for i,x in enumerate(m)])
