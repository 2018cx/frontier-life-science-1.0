import json,sys
sys.path.insert(0,'/app/analysis/scripts')
import netfetch,requests
for term in sys.argv[1:]:
 q={"query":{"type":"terminal","service":"full_text","parameters":{"value":term}},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":200},"results_content_type":["experimental"]}}
 r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=120)
 print('\nTERM',term,'STATUS',r.status_code)
 if r.status_code==204: print('none'); continue
 d=r.json(); print('count',d.get('total_count')); print(' '.join(x['identifier'] for x in d.get('result_set',[])))
