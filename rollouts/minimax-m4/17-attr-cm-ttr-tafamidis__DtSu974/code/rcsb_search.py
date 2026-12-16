import sys, json, requests
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
q={"query":{"type":"terminal","service":"full_text","parameters":{"value":"tafamidis"}},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":100}}}
r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=60)
print(r.status_code); print(r.text[:5000])
