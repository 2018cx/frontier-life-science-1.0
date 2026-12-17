import requests,concurrent.futures,sys,re
from pathlib import Path
def search(q):
 try:
  r=requests.get('https://api.datacite.org/dois',params={'query':'titles.title:("'+q+'")','resource-type-id':'dataset','page[size]':100},timeout=30).json(); rows=[]
  for item in r['data']:
   a=item['attributes']; k=a['titles'][0]['title']; rows.append((item['id'],k[:180]))
  return q,r['meta']['total'],rows
 except Exception as e:return q,str(e),[]
with concurrent.futures.ThreadPoolExecutor(6) as pool:
 for q,n,rows in pool.map(search,sys.argv[1:]):
  print(q,n,flush=True);seen=set()
  for did,k in rows:
   if k in seen:continue
   seen.add(k);print(did,k)
