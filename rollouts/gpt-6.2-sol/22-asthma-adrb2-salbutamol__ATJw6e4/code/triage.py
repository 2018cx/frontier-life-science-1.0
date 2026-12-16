import json,pathlib
for p in sorted(pathlib.Path('data/raw').glob('NCT*')):
 j=json.loads(p.read_text()); proto=j['protocolSection']; result=j.get('resultsSection',{}); des=proto.get('designModule',{}); print('\n',p.stem,j['hasResults'],proto['identificationModule']['briefTitle'],des.get('designInfo')); print([(x['label'],x.get('interventionNames')) for x in proto.get('armsInterventionsModule',{}).get('armGroups',[])])
 for o in result.get('outcomeMeasuresModule',{}).get('outcomeMeasures',[])[:6]:
  print(o['title'],o.get('timeFrame'),o.get('paramType'),o.get('dispersionType'),o.get('unitOfMeasure'),[(x['id'],x['title']) for x in o.get('groups',[])])
  print([(cl.get('title'),[(c.get('title'),[(m['groupId'],m.get('value'),m.get('spread')) for m in c.get('measurements',[])]) for c in cl.get('categories',[])][:5]) for cl in o.get('classes',[])][:4]);print([(a.get('groupIds'),a.get('paramType'),a.get('paramValue'),a.get('ciLowerLimit'),a.get('ciUpperLimit'),a.get('pValue')) for a in o.get('analyses',[])])
