import json,urllib.request,urllib.parse,concurrent.futures
ids=['GCST008970','GCST90077877','GCST90399701','GCST001790']
def get(accession):
 u=f'https://www.ebi.ac.uk/gwas/rest/api/v2/studies/{accession}'
 d=json.load(urllib.request.urlopen(u,timeout=60))
 json.dump(d,open('/app/data/raw/'+accession+'_study.json','w'),indent=2)
 return d
def index(accession):
 s=json.loads(open('/app/data/raw/'+accession+'_study.json').read())['full_summary_stats'].replace('http://ftp','https://ftp')
 d=urllib.request.urlopen(s,timeout=60).read()
 open('/app/data/raw/'+accession+'_index.html','wb').write(d)
 return d.decode()
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
 for r in ex.map(get,ids): print(r['accession_id'],r['initial_sample_size'],r['full_summary_stats'])
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
 for accession,r in zip(ids,ex.map(index,ids)): print(accession,r[:1400])
for trait in ['serum','Urate','Serum urate','serum urate','uric','Uric acid']:
 try:
  u='https://www.ebi.ac.uk/gwas/rest/api/v2/studies?'+urllib.parse.urlencode({'disease_trait':trait,'size':1000})
  d=json.load(urllib.request.urlopen(u,timeout=60))
  json.dump(d,open('/app/data/raw/studies_query_'+trait.replace(' ','_')+'.json','w'))
  print('QUERY',trait,d.get('page'),sorted(set(s['disease_trait'] for s in d.get('_embedded',{}).get('studies',[]) if s['full_summary_stats_available'])))
 except Exception as e:print(e)
