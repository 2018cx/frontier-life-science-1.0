from find import *
d={'trial'+str(i):'https://clinicaltrials.gov/api/v2/studies?query.term='+q+'&filter.advanced=AREA%5BHasResults%5DYES&pageSize=100' for i,q in enumerate(['%22nasal+histamine%22','%22histamine+challenge%22+rhinitis','%22histamine%22+%22sneezing%22','dexchlorpheniramine','chlorpheniramine+maleate','%22histamine%22+%22rhinorrhea%22'])}
seen=set()
for k,v in batch(d).items():
 if not v:continue
 for s in json.loads(v)['studies']:
  i=s['protocolSection']['identificationModule'];n=i['nctId'];
  if n not in seen:print(k,n,i['briefTitle'][:85],[a['name'] for a in s['protocolSection'].get('armsInterventionsModule',{}).get('interventions',[])][:5]);seen.add(n)
