import requests,concurrent.futures as cf,sys
from pathlib import Path
def get(line):
 name,url=line.split();p=Path(name)
 try:
  with requests.get(url,stream=True,timeout=40) as r:
   print(name,r.status_code,r.headers.get('content-length'),r.headers.get('content-range'),flush=True)
   if r.ok:
    with p.open('wb') as f:
     for chunk in r.iter_content(131072):f.write(chunk)
    with open('sources','a') as f:f.write(line+'\n')
 except Exception as e:print(name,e)
with cf.ThreadPoolExecutor(10) as ex:list(ex.map(get,sys.stdin.read().strip().splitlines()))
