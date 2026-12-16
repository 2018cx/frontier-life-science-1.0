import concurrent.futures,requests,json
from pathlib import Path
out=Path('data/raw')
def rcsb(word):
 return ('https://search.rcsb.org/rcsbsearch/v2/query',{'json':json.dumps({'query':{'type':'terminal','service':'full_text','parameters':{'value':word}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':50}}})})
def ct(word):
 return ('https://clinicaltrials.gov/api/v2/studies',{'query.term':word,'pageSize':100,'countTotal':'true','fields':'NCTId,BriefTitle,InterventionName,OutcomeMeasureTitle'})
qs={'rcsb_sal':rcsb('salbutamol'),'rcsb_alb':rcsb('albuterol'),'ct2':ct('(albuterol OR salbutamol) AND (methacholine OR allergen OR exercise OR bronchospasm)'), 'ct3':ct('(albuterol OR salbutamol) AND asthma AND AREA[HasResults]true'), 'bio':('https://www.ebi.ac.uk/biostudies/api/v1/search',{'query':'"airway smooth muscle" asthma','pageSize':50}), 'datacite':('https://api.datacite.org/dois',{'query':'(salbutamol OR albuterol) AND (asthma OR adrenoceptor OR methacholine)','page[size]':100})}
def f(x):
 k,(url,pa)=x
 try:
  r=requests.get(url,params=pa,timeout=22); print(k,r.status_code,len(r.content)); (out/k).write_bytes(r.content)
 except Exception as e: print(k,e)
list(concurrent.futures.ThreadPoolExecutor().map(f,qs.items()))
for k in qs:
 try:
  j=json.loads((out/k).read_text());
  if k.startswith('rcsb'): print(k,j.get('total_count'),[x['identifier'] for x in j.get('result_set',[])])
  if k.startswith('ct'):
   print(k,j.get('totalCount')); print('\n'.join(f'{x["nctId"]}: {x["briefTitle"]}' for s in j['studies'] if (x:=s['protocolSection']['identificationModule'])))
  if k=='bio': print(k,[(x.get('accession'),x.get('title')) for x in j['hits']])
  if k=='datacite': print(k,[(x['id'],x['attributes']['titles'][0]['title']) for x in j['data'] if x['attributes']['types']['resourceTypeGeneral']=='Dataset'][:65])
 except Exception as e: print(k,e)
