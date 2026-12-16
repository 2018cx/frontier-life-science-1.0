import json
for f in ['t1','t2','t0']:
 for s in json.load(open(f))['studies']:
  p=s['protocolSection'];i=p['identificationModule']['nctId'];o=s['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'];spec={'NCT00618410':([0,1,2,3],0,1),'NCT02402465':([0,1,2,5],1,2),'NCT00972504':([0,1,2],0,3),'NCT02246166':([11,12],1,0)}
  if i not in spec:continue
  ix,a,b=spec[i];print(i,p['armsInterventionsModule']['interventions'][0] if f=='t0' else '')
  for j in ix:
   x=o[j];print(x['title'],x['timeFrame'],x['denoms'],x.get('description','')[:220]);
   for h in x['classes']:
    ms=h['categories'][0]['measurements'];v,w=ms[a],ms[b];print(h.get('title',''),v,w,'diff',round(float(w['value'])-float(v['value']),3))
