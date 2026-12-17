from checktrials import *
for arg in sys.argv[1:]:
 n,*ii=arg.split(':');j=json.load(open(raw/(n+'.json'))); m=j['protocolSection']['designModule'];print(n,j['protocolSection']['identificationModule']['briefTitle'],m.get('designInfo',{}).get('allocation'),m.get('designInfo',{}).get('maskingInfo',{}).get('masking'))
 if 'resultsSection' not in j:continue
 for i,o in enumerate(outcomes(n)):
  if ii and str(i) not in ii:continue
  print(i,o['title'][:66],o.get('timeFrame','')[:33],o.get('paramType'),o.get('dispersionType'),o.get('unitOfMeasure'))
  if i==0 or (ii and str(i)==ii[0]):print([g['title'][:46] for g in o.get('groups',[])])
  for c in o.get('classes',[])[:8]:
   for v in c['categories'][:4]:print(c.get('title','')[:45],v.get('title','')[:28],[str(x['value']) for x in c.get('denoms',o.get('denoms',[{}]))[0].get('counts',[])],['/'.join(str(x.get(f,'')) for f in ['value','spread','lowerLimit','upperLimit']).rstrip('/') for x in v['measurements']])
