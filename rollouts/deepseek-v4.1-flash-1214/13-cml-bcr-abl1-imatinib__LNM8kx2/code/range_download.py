from net import requests
import sys,time,os
url,out=sys.argv[1],sys.argv[2]
r=requests.head(url,timeout=30); n=int(r.headers['Content-Length']); chunk=8*1024*1024
with open(out,'wb') as f:
 for start in range(0,n,chunk):
  end=min(n-1,start+chunk-1)
  for a in range(12):
   try:
    x=requests.get(url,headers={'Range':f'bytes={start}-{end}'},timeout=90)
    if x.status_code==206 and len(x.content)==end-start+1:break
   except Exception: pass
   time.sleep(1+a)
  else: raise RuntimeError((start,end))
  f.write(x.content); f.flush(); print(f'{end+1}/{n}',flush=True)
print('complete',os.path.getsize(out))
