import requests,time,os,sys
from concurrent.futures import ThreadPoolExecutor
url=sys.argv[1];out=sys.argv[2];total=int(sys.argv[3]);chunk=2_000_000;workers=16
if os.path.exists(out):os.remove(out)
ranges=[(s,min(total-1,s+chunk-1)) for s in range(0,total,chunk)]
def get(se):
 s,e=se
 for k in range(8):
  try:
   r=requests.get(url,headers={'Range':f'bytes={s}-{e}'},timeout=(15,90))
   if r.status_code==206 and len(r.content)==e-s+1:return r.content
  except Exception:pass
  time.sleep(1)
 raise RuntimeError((s,e))
t=time.time();done=0
with ThreadPoolExecutor(max_workers=workers) as ex:
 for i,b in enumerate(ex.map(get,ranges),1):
  with open(out,'ab') as f:f.write(b)
  done+=len(b)
  if i%20==0:print(done,'/',total,'sec',round(time.time()-t,1),flush=True)
print('complete',os.path.getsize(out),round(time.time()-t,1))
