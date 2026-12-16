import json,os
print('cv',os.path.getsize('cv.gz') if os.path.exists('cv.gz') else '-')
for k in ['04030598','05139810','02586805']:
 j=json.load(open(k));p=j['protocolSection'];print(k,p['designModule']['designInfo'],[(x['name'],x.get('otherNames')) for x in p['armsInterventionsModule']['interventions']]);print(p['eligibilityModule']['eligibilityCriteria'][:480]);
 for i in ([0,5,6] if k=='04030598' else [0]):
  x=j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][i];print(i,x['title'],x['paramType'],x.get('dispersionType'),x['unitOfMeasure'],[g['title'] for g in x['groups']],x['denoms']);print(x['classes']);print(x.get('description','')[:500])
