import json, urllib.request
url='https://search.rcsb.org/rcsbsearch/v2/query'
for term in ['PT2977','belzutifan','PT2385','PT2399','HIF-2alpha PAS-B']:
 q={'query':{'type':'terminal','service':'full_text','parameters':{'value':term}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}}
 req=urllib.request.Request(url,data=json.dumps(q).encode(),headers={'Content-Type':'application/json'})
 try:
  d=json.load(urllib.request.urlopen(req)); print(term,d.get('total_count'),[x['identifier'] for x in d.get('result_set',[])][:30])
 except Exception as e: print(term,e)
