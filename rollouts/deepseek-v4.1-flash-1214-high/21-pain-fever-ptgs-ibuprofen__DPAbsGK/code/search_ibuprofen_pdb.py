import requests, json
for phrase in ['ibuprofen','2-(4-isobutylphenyl)propionic acid']:
 q={"query":{"type":"terminal","service":"full_text","parameters":{"value":phrase}},"return_type":"entry","request_options":{"return_all_hits":True}}
 r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=60)
 print(phrase,r.status_code,r.text[:1000])
