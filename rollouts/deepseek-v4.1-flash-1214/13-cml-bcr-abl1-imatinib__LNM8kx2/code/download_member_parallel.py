from net import requests
from remote_zip import RemoteZip
import sys,concurrent.futures,struct,time,os,zlib
url,sub,out=sys.argv[1],sys.argv[2],sys.argv[3]; workers=int(sys.argv[4]) if len(sys.argv)>4 else 32
z=RemoteZip(url); name=[k for k in z.entries if sub in k][0]; method,cs,us,off=z.entries[name]
h=z.get(off,off+29); nl,xl=struct.unpack_from('<HH',h,26); start=off+30+nl+xl; chunk=1024*1024
with open(out+'.deflate','wb') as f:f.truncate(cs)
done=0
def work(ab):
 a,b=ab
 for k in range(20):
  try:
   r=requests.get(url,headers={'Range':f'bytes={a}-{b}'},timeout=120)
   if r.status_code==206 and len(r.content)==b-a+1:return a,r.content
  except Exception:pass
  time.sleep(.5*(k+1))
 raise RuntimeError((a,b))
ranges=[(s,min(start+cs-1,s+chunk-1)) for s in range(start,start+cs,chunk)]
with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
 for fu in concurrent.futures.as_completed([ex.submit(work,r) for r in ranges]):
  a,b=fu.result()
  with open(out+'.deflate','r+b') as f:f.seek(a-start);f.write(b)
  done+=len(b)
  if done%(20*chunk)<chunk:print(f'{done}/{cs}',flush=True)
print('compressed complete',name,cs,us)
d=zlib.decompressobj(-15); total=0
with open(out+'.deflate','rb') as src,open(out,'wb') as dst:
 while True:
  x=src.read(2*1024*1024)
  if not x:break
  y=d.decompress(x);dst.write(y);total+=len(y)
 y=d.flush();dst.write(y);total+=len(y)
print('decompressed',total)
