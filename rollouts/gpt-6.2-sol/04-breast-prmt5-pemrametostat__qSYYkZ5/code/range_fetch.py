from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os,requests,hashlib,json,time
D=Path('/app/data/raw'); meta=json.load(open('/app/analysis/depmap_metadata.json')); byid={x['id']:x for x in meta['files']}
files={'gene_effect.csv':51064667,'expression.csv':51065489,'damaging.csv':51065747,'abs_cn.csv':51065303}; step=8<<20
def one(z):
 n,i,s,e=z; loc=D/'ranges'/n; loc.mkdir(exist_ok=True,parents=True); p=loc/str(s)
 if p.exists() and p.stat().st_size==e-s+1:return
 for attempt in range(4):
  try:
   u=f'https://ndownloader.figshare.com/files/{i}'; r=requests.get(u,headers={'Range':f'bytes={s}-{e}'},timeout=(15,65)); assert r.status_code==206 and r.headers['Content-Range']==f'bytes {s}-{e}/{byid[i]["size"]}' and len(r.content)==e-s+1,(r.status_code,r.headers.get('Content-Range'));p.write_bytes(r.content);return
  except Exception as ex:print(n,s,attempt,ex,flush=True)
 raise IOError(z)
def entire(x):
 n,i=x;p=D/n
 if p.exists():return
 m=byid[i]; loc=D/'ranges'/n; offsets=list(range(0,m['size'],step))
 with ThreadPoolExecutor(10) as e:list(e.map(one,((n,i,s,min(s+step,m['size'])-1) for s in offsets)))
 h=hashlib.md5(); pp=D/(n+'.ranged')
 with pp.open('wb') as f:
  for s in offsets:
   b=(loc/str(s)).read_bytes(); f.write(b);h.update(b)
 assert h.hexdigest()==m['computed_md5']; pp.replace(p); print('MD5 OK',n,h.hexdigest(),flush=True)
with ThreadPoolExecutor(4) as e:list(e.map(entire,files.items()))
