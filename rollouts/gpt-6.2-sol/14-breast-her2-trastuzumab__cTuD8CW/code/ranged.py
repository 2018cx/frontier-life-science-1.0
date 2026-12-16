from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from dep_fetch import A,files,select,requests,csv
import sys,time, re

def run(k):
 p=A/f'dep_{k}_complete.csv'; chunk=5_000_000
 url=f'https://api.figshare.com/v2/file/download/{files[k]}'
 def fetch(bound):
  lo,hi,total=bound
  for attempt in range(4):
   try:
    with requests.get(url,headers={'Range':f'bytes={lo}-{hi}'},timeout=(20,75)) as r:
     assert r.status_code==206,(r.status_code,lo)
     assert r.headers.get('Content-Range')==f'bytes {lo}-{hi}/{total}',r.headers
     data=r.content; assert len(data)==hi-lo+1,len(data)
     return data
   except Exception as e:
    if attempt==3:raise
    print(k,'retry',lo,type(e).__name__,flush=True)
 with requests.get(url,headers={'Range':'bytes=0-99'},timeout=15,stream=True) as r:
  n=int(r.headers['Content-Range'].split('/')[-1])
 print(k,'bytes',n,flush=True)
 with ThreadPoolExecutor(max_workers=36) as e, p.open('w',newline='') as f:
  w=csv.writer(f); carry=b''; idx=None; count=0
  for ii,block in enumerate(e.map(fetch,[(i,min(i+chunk-1,n-1),n) for i in range(0,n,chunk)])):
   lines=(carry+block).split(b'\n'); carry=lines.pop()
   for row in csv.reader(x.decode('utf-8-sig') for x in lines):
    if idx is None:idx=[j for j,v in enumerate(row) if j==0 or v.split(' (')[0] in select]
    if row:w.writerow([row[j] for j in idx]); count+=1
   if ii%10==0:print(k,'blocks',ii+1,'rows',count,flush=True); f.flush()
  if carry:
   row=next(csv.reader([carry.decode()])); w.writerow([row[j] for j in idx]); count+=1
 print(k,'complete rows',count-1,flush=True)
if __name__=='__main__':run(sys.argv[1])
