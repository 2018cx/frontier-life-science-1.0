import json
P='/app/data/raw/'
for n,idx in {'NCT00174915':[0,3,5,9],'NCT00325195':[0,1,2],'NCT04772313':[0,3],'NCT02956278':[0,1,2],'NCT01988402':[0,3],'NCT01451645':[0,1],'NCT00175019':[1,2,7,8,11,12],'NCT01493531':[0,1,2],'NCT03274063':[0,1,2,3]}.items():
 d=json.load(open(P+n));p=d['protocolSection'];r=d['resultsSection'];print('\n',n,p['designModule']['designInfo']);
 for a in p['armsInterventionsModule']['armGroups']:print('ARM',a['label'],a.get('description',''))
 for i in idx:
  o=r['outcomeMeasuresModule']['outcomeMeasures'][i]; print(i,o['title'],o['timeFrame'],o['paramType'],o.get('dispersionType'),o['unitOfMeasure']); print(o.get('description',''));print(o.get('populationDescription',''));print([(v['id'],v['title']) for v in o['groups']]);
  for c in o['classes']:
   for den in c.get('denoms',[]):print('class denom',c.get('title'),den)
   for v in c['categories']:print(c.get('title'),v.get('title'),v['measurements']);
  print('denom',o['denoms']); print('analyses',o.get('analyses'))
