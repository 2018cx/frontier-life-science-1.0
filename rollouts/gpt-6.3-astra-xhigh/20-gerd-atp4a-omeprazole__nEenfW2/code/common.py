from pathlib import Path
import requests, concurrent.futures as futures, sys, json, re, time, hashlib, os
from urllib.parse import urlencode,quote
base=Path('/app/analysis')
raw=base/'raw'
tab=base/'tables'
def get(url,name,params=None,timeout=55,save=True):
 path=raw/name
 if path.exists(): return path.read_bytes()
 for attempt in range(3):
  try:
   r=requests.get(url,params=params,timeout=timeout)
   r.raise_for_status()
   if save:
    path.write_bytes(r.content)
    with open(base/'sources.tsv','a') as out: print(name,len(r.content),hashlib.sha256(r.content).hexdigest(),r.url,sep='\t',file=out)
   return r.content
  except Exception as exc:
   if attempt==2 or '404' in str(exc): raise
   time.sleep(1)
def pool(fn,jobs,n=7):
 with futures.ThreadPoolExecutor(n) as t:
  tasks={t.submit(fn,x):x for x in jobs}
  for task in futures.as_completed(tasks):
   try:
    res=task.result()
    if res is not None: print(res,flush=True)
   except Exception as e: print('ERROR',tasks[task],repr(e)[:250],flush=True)
