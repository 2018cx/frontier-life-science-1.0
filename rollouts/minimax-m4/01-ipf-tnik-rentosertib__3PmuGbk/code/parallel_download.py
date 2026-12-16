#!/usr/bin/env python3
"""Parallel HTTP range downloader with per-segment resume and size verification."""
import sys,os,requests,math,time
from concurrent.futures import ThreadPoolExecutor
url,dest=sys.argv[1],sys.argv[2]
workers=int(sys.argv[3]) if len(sys.argv)>3 else 16
seg_mb=int(sys.argv[4]) if len(sys.argv)>4 else 16
h=requests.head(url,timeout=60,allow_redirects=True); h.raise_for_status(); total=int(h.headers['content-length'])
seg=seg_mb*1024*1024; n=math.ceil(total/seg); partdir=dest+'.parts'; os.makedirs(partdir,exist_ok=True)
def get(i):
    a=i*seg; b=min(total-1,a+seg-1); p=os.path.join(partdir,f'{i:05d}')
    expected=b-a+1
    if os.path.exists(p) and os.path.getsize(p)==expected: return i,expected,'cached'
    for attempt in range(8):
      try:
        with requests.get(url,headers={'Range':f'bytes={a}-{b}'},stream=True,timeout=(30,120)) as r:
          if r.status_code!=206: raise RuntimeError(f'status {r.status_code}')
          with open(p+'.tmp','wb') as fh:
            for chunk in r.iter_content(1024*1024):
              if chunk: fh.write(chunk)
        if os.path.getsize(p+'.tmp')!=expected: raise RuntimeError('short segment')
        os.replace(p+'.tmp',p); return i,expected,'downloaded'
      except Exception as e:
        err=e; time.sleep(min(2**attempt,30))
    raise RuntimeError(f'segment {i} failed: {err}')
with ThreadPoolExecutor(max_workers=workers) as ex:
    for i,size,status in ex.map(get,range(n)):
      if status!='cached': print(i,size,status,flush=True)
with open(dest,'wb') as out:
    for i in range(n):
      with open(os.path.join(partdir,f'{i:05d}'),'rb') as fh:
        while True:
          b=fh.read(1024*1024)
          if not b: break
          out.write(b)
if os.path.getsize(dest)!=total: raise SystemExit('final size mismatch')
print('DONE',dest,total,'bytes',n,'segments',flush=True)
