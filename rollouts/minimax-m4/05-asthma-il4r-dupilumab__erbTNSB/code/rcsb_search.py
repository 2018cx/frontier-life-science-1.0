import sys, json
sys.path.insert(0,'/app/analysis')
from net_dns import install
install()
import requests
term=sys.argv[1]
payload={"query":{"type":"terminal","service":"full_text","parameters":{"value":term}},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":100},"results_content_type":["experimental"]}}
r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=payload,timeout=60)
print(r.status_code)
print(r.text)
