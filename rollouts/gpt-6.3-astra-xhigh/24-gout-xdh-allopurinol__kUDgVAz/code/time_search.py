from fetch import *
import re

def search(q):
 p={'query.term':q,'filter.advanced':'AREA[HasResults]true','pageSize':400,'fields':'NCTId,BriefTitle,OutcomeMeasuresModule,DesignModule'}
 j=requests.get('https://clinicaltrials.gov/api/v2/studies',params=p,timeout=45).json();lines=[]
 for s in j['studies']:
  id=s['protocolSection']['identificationModule']; m=s['protocolSection']['designModule'];o=s.get('resultsSection',{}).get('outcomeMeasuresModule',{}).get('outcomeMeasures',[])
  for i,k in enumerate(o):
   gr=' '.join(t.get('title','') for t in k.get('groups',[]));t=k.get('title','');tf=k.get('timeFrame','');
   if (re.search('uric acid|urate',t,re.I) and re.search('allopurinol',gr,re.I) and re.search('day|week|hour',tf,re.I)) or ('gout' in q and re.search('flare|crystal|urate deposit',t,re.I)):
    lines.append(' '.join([id['nctId'],str(i),t[:73],tf[:60],gr[:105]]))
 return lines
with concurrent.futures.ThreadPoolExecutor(3) as ex:
 for ls in ex.map(search,['AREA[InterventionName]allopurinol','"early gout" OR "asymptomatic hyperuricemia"','pegloticase AND gout']):
  for l in ls:print(l,flush=True)
