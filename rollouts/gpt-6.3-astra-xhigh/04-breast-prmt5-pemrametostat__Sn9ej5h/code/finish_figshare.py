"""Fetch a public Figshare object by ranges, preserving an existing verified prefix."""
import os,sys,time,hashlib,re
from concurrent.futures import ThreadPoolExecutor
import requests
fid, name=sys.argv[1:3]; size=int(sys.argv[3]); expected=sys.argv[4] if len(sys.argv)>4 else None
url=f'https://ndownloader.figshare.com/files/{fid}'
path='/app/analysis/data/'+name
fd=os.open(path,os.O_RDWR|os.O_CREAT,0o644)
start=os.fstat(fd).st_size
stride=6*1024*1024
holes=[]
x=0
while x<start:
    try:
        st=os.lseek(fd,x,os.SEEK_DATA)
    except OSError as exc:
        if exc.errno!=6: raise
        holes.append((x,start)); break
    if st>x: holes.append((x,st))
    x=os.lseek(fd,st,os.SEEK_HOLE)
if start<size: holes.append((start,size))
ranges=[(i,min(i+stride,end)-1) for lo,end in holes for i in range(lo,end,stride)]
print('missing byte ranges',holes,flush=True)
print(name,'existing prefix',start,'total',size,'ranges',len(ranges),flush=True)
def fetch(span):
 lo,hi=span
 for attempt in range(8):
  try:
   r=requests.get(url,headers={'Range':f'bytes={lo}-{hi}'},timeout=(25,100)); r.raise_for_status()
   assert r.headers.get('Content-Range')==f'bytes {lo}-{hi}/{size}' and len(r.content)==hi-lo+1
   assert os.pwrite(fd,r.content,lo)==len(r.content)
   return lo,hi
  except Exception as e:
   print(name,span,'retry',attempt,type(e).__name__,flush=True);time.sleep(min(attempt+1,4))
 raise RuntimeError(span)
with ThreadPoolExecutor(max_workers=10) as pool:
 for i,span in enumerate(pool.map(fetch,ranges),1):
  if i%5==0 or i==len(ranges): print(name,'completed',i,'of',len(ranges),flush=True)
os.close(fd)
with open(path,'rb') as f: md5=hashlib.file_digest(f,'md5').hexdigest()
print(name,os.path.getsize(path),'md5',md5,flush=True)
assert not expected or md5==expected
