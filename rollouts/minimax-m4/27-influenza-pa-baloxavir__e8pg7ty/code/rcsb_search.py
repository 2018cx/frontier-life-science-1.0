from netutil import get
import json,sys
q=sys.argv[1] if len(sys.argv)>1 else 'baloxavir'
body={"query":{"type":"full_text","service":"full_text","parameters":{"value":q}},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":100},"results_content_type":["experimental"]}}
r=get('https://search.rcsb.org/rcsbsearch/v2/query',json=body,headers={'Content-Type':'application/json'})
print(r.text)
