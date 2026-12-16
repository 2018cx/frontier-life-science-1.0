import json
s=json.load(open('trial2'))['studies'][1];o=s['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'];print(o[0]['title'],o[0]['groups'],o[0]['description'][:480]);
for j in [0,3,4]:
 for c in o[j]['classes']:
  v=[float(q['value']) for q in c['categories'][0]['measurements']];print(c.get('title','primary'),v,[round(z-v[-1],3) for z in v[:-1]])
print(json.load(open('t0'))['studies'][1]['protocolSection']['identificationModule']['officialTitle']);exec(open('fit.py').read().split('for p in')[0]);coords('8x64','B','Y5R');
