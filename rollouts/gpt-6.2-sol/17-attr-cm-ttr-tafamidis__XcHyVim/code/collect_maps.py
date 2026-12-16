import requests, concurrent.futures
from pathlib import Path
p=Path('/app/data/raw')
def f(em):
 n=em[4:]; u=f'https://ftp.ebi.ac.uk/pub/databases/emdb/structures/{em}/map/emd_{n}.map.gz'
 try:
  r=requests.get(u,timeout=35);print(em,r.status_code,len(r.content));
  if r.ok:(p/(em+'.map.gz')).write_bytes(r.content)
 except Exception as e:print(em,e)
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(f,['EMD-15361','EMD-26587','EMD-17738']))
