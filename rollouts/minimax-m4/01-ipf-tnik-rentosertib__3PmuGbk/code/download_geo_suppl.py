#!/usr/bin/env python3
"""Download named GEO supplementary files to /app/data/raw/geo."""
import sys,os,requests
root='/app/data/raw/geo'
for u in sys.argv[1:]:
 u=u.replace('ftp://','https://'); fn=u.split('/')[-1]; dest=os.path.join(root,fn)
 if os.path.exists(dest) and os.path.getsize(dest)>0: print('cached',dest,os.path.getsize(dest),flush=True); continue
 with requests.get(u,stream=True,timeout=300) as r:
  r.raise_for_status(); n=0
  with open(dest+'.part','wb') as fh:
   for chunk in r.iter_content(1024*1024):
    if chunk: fh.write(chunk); n+=len(chunk)
 os.replace(dest+'.part',dest); print('downloaded',dest,n,flush=True)
