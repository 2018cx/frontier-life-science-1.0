from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
import requests,sys,time

url=sys.argv[1];target=Path(sys.argv[2]);workers=int(sys.argv[3]) if len(sys.argv)>3 else 16
size=int(sys.argv[4]);target.parent.mkdir(exist_ok=True,parents=True)
if not target.exists() or target.stat().st_size!=size:
 with target.open('wb') as f:f.truncate(size)
block=1024*1024;ranges=[(b,min(size-1,b+block-1)) for b in range(0,size,block)]
def fetch(se):
 b,e=se
 for attempt in range(8):
  try:
   res=requests.get(url,headers={'Range':f'bytes={b}-{e}'},timeout=(20,90));res.raise_for_status()
   if len(res.content)!=e-b+1:raise IOError((b,e,len(res.content)))
   with target.open('r+b') as f:
    f.seek(b);f.write(res.content);f.flush()
   return len(res.content)
  except Exception:
   if attempt==7:raise
   time.sleep(min(60,2**attempt))
start=time.time();done=0
with ThreadPoolExecutor(max_workers=workers) as pool:
 tasks=[pool.submit(fetch,x) for x in ranges]
 for i,t in enumerate(as_completed(tasks),1):
  done+=t.result()
  if i%20==0 or i==len(tasks):print(i,'/',len(tasks),'MiB',round(done/2**20,1),'seconds',round(time.time()-start),flush=True)
print(target,size,target.stat().st_size)
