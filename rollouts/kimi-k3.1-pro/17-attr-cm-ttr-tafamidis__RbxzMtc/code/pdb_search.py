import requests
for term in ['transthyretin fibril','ATTRwt','ATTRv','V122I fibril']:
 r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json={'query':{'type':'terminal','service':'full_text','parameters':{'value':term}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}},timeout=60)
 print('SEARCH',term,r.status_code)
 if r.status_code==200:
  d=r.json();print(d.get('total_count'),[x['identifier'] for x in d.get('result_set',[])])
