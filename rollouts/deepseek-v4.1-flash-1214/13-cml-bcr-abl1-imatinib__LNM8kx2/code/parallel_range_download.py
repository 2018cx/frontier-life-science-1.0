from net import requests
import sys,time,os,concurrent.futures,threading
url,out=sys.argv[1],sys.argv[2]; workers=int(sys.argv[3]) if len(sys.argv)>3 else 24
r=requests.head(url,timeout=60); n=int(r.headers['Content-Length']); chunk=1024*1024
ranges=[(s,min(n-1,s+chunk-1)) for s in range(0,n,chunk)]
with open(out,'wb') as f:f.truncate(n)
done=0; lock=threading.Lock()
def work(se):
 s,e=se
 for a in range(15):
  try:
   x=requests.get(url,headers={'Range':f'bytes={s}-{e}'},timeout=120)
   if x.status_code==206 and len(x.content)==e-s+1:
    with open(out,'r+b') as f:f.seek(s);f.write(x.content)
    return len(x.content)
  except Exception: pass
  time.sleep(0.5*(a+1))
 raise RuntimeError((s,e))
with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
 for z in concurrent.futures.as_completed([ex.submit(work,r) for r in ranges]):
  done+=z; z.result()
  if done%(20*chunk)<chunk: print(f'{done}/{n}',flush=True)
print('complete',os.path.getsize(out))
