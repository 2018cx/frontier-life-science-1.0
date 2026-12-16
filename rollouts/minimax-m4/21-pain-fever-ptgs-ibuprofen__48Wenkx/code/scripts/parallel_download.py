"""Download a public file with byte-range requests, then verify its size."""
import sys, os, time
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,'/app/analysis/scripts')
import dnsfix, requests
url,out=sys.argv[1],sys.argv[2]
workers=int(sys.argv[3]) if len(sys.argv)>3 else 8
h=requests.head(url,timeout=60); h.raise_for_status()
size=int(h.headers['content-length']); assert h.headers.get('accept-ranges')=='bytes'
chunk=32*1024*1024
ranges=[(i,min(i+chunk-1,size-1)) for i in range(0,size,chunk)]
partdir=out+'.parts'; os.makedirs(partdir,exist_ok=True)
def get(rng):
 a,b=rng; fn=f'{partdir}/{a:012d}-{b:012d}'
 if os.path.exists(fn) and os.path.getsize(fn)==b-a+1: return 'cached'
 for attempt in range(8):
  try:
   r=requests.get(url,headers={'Range':f'bytes={a}-{b}'},timeout=900)
   if r.status_code==206 and len(r.content)==b-a+1:
    open(fn,'wb').write(r.content); return 'ok'
   status=f'{r.status_code}/{len(r.content)}'
  except Exception as e: status=type(e).__name__
  time.sleep(2*(attempt+1))
 return status
with ThreadPoolExecutor(max_workers=workers) as ex:
 for n,res in enumerate(ex.map(get,ranges)):
  print(n+1,len(ranges),res,flush=True)
with open(out,'wb') as fo:
 for a,b in ranges:
  fn=f'{partdir}/{a:012d}-{b:012d}'
  with open(fn,'rb') as fi:
   while True:
    x=fi.read(8*1024*1024)
    if not x: break
    fo.write(x)
assert os.path.getsize(out)==size,(os.path.getsize(out),size)
print('downloaded',out,size)
