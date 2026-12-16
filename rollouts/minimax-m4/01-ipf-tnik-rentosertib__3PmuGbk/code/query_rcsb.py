#!/usr/bin/env python3
import json, requests
q={"query":{"type":"terminal","service":"full_text","parameters":{"value":"TNIK"}},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":100},"results_content_type":["experimental"]}}
r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=60)
print(r.status_code,len(r.content)); print(r.text[:10000])
open('/app/analysis/logs/rcsb_tnik_search.json','wb').write(r.content)
