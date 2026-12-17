import requests,concurrent.futures
q=['"monosodium urate"','"gout" AND "DECT"','"gout" AND "crystallization"','"gout" AND "ultrasound"','"gout" AND "tophi"','"urate" AND "solubility"','"gout" AND "crystallisation"','"gout" AND "dual-energy"']
def search(query):
 try:
  j=requests.get('https://api.datacite.org/dois',params={'query':query,'resource-type-id':'dataset','page[size]':200},timeout=30).json();return [(x['id'],x['attributes']['titles'][0]['title'][:147]) for x in j['data']]
 except Exception as e:return [(query,str(e))]
seen=set()
with concurrent.futures.ThreadPoolExecutor(6) as p:
 for hits in p.map(search,q):
  for id,k in hits:
   if k not in seen:print(id,k,flush=True);seen.add(k)
