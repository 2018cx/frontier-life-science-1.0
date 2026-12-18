import os, sys, time, requests
from concurrent.futures import ThreadPoolExecutor, as_completed
url, out = sys.argv[1], sys.argv[2]
n = int(sys.argv[3]) if len(sys.argv)>3 else 16
h=requests.get(url,stream=True,timeout=(30,300)); h.raise_for_status()
size=int(h.headers['Content-Length']); final=h.url
ranges=[]
for i in range(n):
 a=(size*i)//n; b=(size*(i+1))//n-1; ranges.append((i,a,b))
def get(x):
 i,a,b=x; part=f'{out}.part{i}'
 if os.path.exists(part) and os.path.getsize(part)==b-a+1:return i
 for attempt in range(4):
  try:
   r=requests.get(final,headers={'Range':f'bytes={a}-{b}'},timeout=(30,300),stream=True); r.raise_for_status()
   if r.status_code!=206: raise RuntimeError(f'no range {r.status_code}')
   with open(part,'wb') as w:
    for chunk in r.iter_content(1024*1024): w.write(chunk)
   if os.path.getsize(part)!=(b-a+1): raise RuntimeError('short')
   return i
  except Exception:
   if attempt==3: raise
with ThreadPoolExecutor(n) as ex:
 futs=[ex.submit(get,x) for x in ranges]
 for k,f in enumerate(as_completed(futs)):
  f.result(); print(k+1,'/',n,flush=True)
with open(out,'wb') as w:
 for i in range(n):
  p=f'{out}.part{i}'
  with open(p,'rb') as r:
   while True:
    z=r.read(8*1024*1024)
    if not z:break
    w.write(z)
  os.remove(p)
print(out,os.path.getsize(out),flush=True)
