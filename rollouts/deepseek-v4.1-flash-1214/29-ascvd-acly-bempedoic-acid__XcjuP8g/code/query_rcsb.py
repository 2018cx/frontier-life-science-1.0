import sys,requests,json,os; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
queries={
 'bempedoic':('full_text','bempedoic'),
 'etc1002':('full_text','ETC-1002'),
 'acly':('full_text','ACLY'),
}
for name,(svc,val) in queries.items():
 q={"query":{"type":"terminal","service":svc,"parameters":{"value":val}},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":100}}}
 r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=60)
 print(name,r.status_code,len(r.content))
 open(f'/app/data/raw/rcsb_search_{name}.json','wb').write(r.content)
 if r.status_code==200:
  d=r.json(); print('total',d['total_count'],[x['identifier'] for x in d['result_set'][:50]])
