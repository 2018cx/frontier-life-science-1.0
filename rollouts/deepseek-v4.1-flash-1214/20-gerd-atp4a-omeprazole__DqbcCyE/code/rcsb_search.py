import requests, json
q={
 "query":{"type":"terminal","service":"full_text","parameters":{"value":"omeprazole ATP4A"}},
 "return_type":"entry","request_options":{"paginate":{"start":0,"rows":100},"results_content_type":["experimental"]}
}
r=requests.get('https://search.rcsb.org/rcsbsearch/v2/query',params={'json':json.dumps(q)},timeout=60)
print(r.status_code)
print(r.text[:20000])
