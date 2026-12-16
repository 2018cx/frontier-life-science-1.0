#!/usr/bin/env python3
import sys,json
sys.path.insert(0,'analysis/scripts')
import net,requests
for term in sys.argv[1:]:
 q={"query":{"type":"terminal","service":"full_text","parameters":{"value":term}},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":100}}}
 r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=120)
 print('\nTERM',term,'status',r.status_code,'len',len(r.content)); print(r.text[:10000])
