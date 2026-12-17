import requests,concurrent.futures
from pathlib import Path
qs=['monosodium urate','urate crystals','urate crystallization','gout DECT','urate solubility','gout ultrasound','urate supersaturation','gout dual energy','MSU crystals']
def s(q):
 try:
  j=requests.get('https://zenodo.org/api/records',params={'q':'"'+q+'"','size':80,'type':'dataset'},timeout=30).json()['hits'];return q,[(r['id'],r['metadata']['title'][:110],[k['key'] for k in r.get('files',[])][:3]) for r in j['hits']]
 except Exception as e:return q,e
with concurrent.futures.ThreadPoolExecutor(4) as ex:
 for q,v in ex.map(s,qs):print(q,str(v)[:1700],flush=True)
