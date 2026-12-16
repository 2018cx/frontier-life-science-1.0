import json,sys
for fn in sys.argv[1:]:
 a=fn.split(':');d=json.load(open(a[0]+'.json'));p=d['protocolSection'];print(a[0],p['identificationModule']['briefTitle'],p['designModule'].get('designInfo'));print([(i['label'],i.get('interventionNames')) for i in p['armsInterventionsModule']['armGroups']]);
 for j in a[1:]:
  m=d['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][int(j)];print({k:v for k,v in m.items() if k not in ['analyses','groups','classes']});print([(x['id'],x['title']) for x in m['groups']]);print(m['classes'])
