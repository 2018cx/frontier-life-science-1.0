import requests,concurrent.futures,time
from pathlib import Path
import sys
s='GCST90728698'; size=347476808
u=f'http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90728001-GCST90729000/{s}/{s}.tsv.gz';root=Path('/app/data/raw'); width=11*1024*1024
pieces=[(i,min(i+width,size)-1) for i in range(0,size,width)]
def part(t):
 a,b=t; path=root/f'{s}.part.{a}';
 for k in range(4):
  if path.exists() and path.stat().st_size==b-a+1:return
  try:
   with requests.get(u,headers={'Range':f'bytes={a}-{b}','Accept-Encoding':'identity'},stream=True,timeout=(12,40)) as r:
    if r.status_code!=206 or r.headers.get('Content-Range')!=f'bytes {a}-{b}/{size}':raise RuntimeError((r.status_code,r.headers.get('Content-Range')))
    with path.open('wb') as f:
     for c in r.iter_content(512*1024):f.write(c)
   if path.stat().st_size!=b-a+1:raise RuntimeError(path.stat().st_size)
   print('done',a,b,flush=True); return
  except Exception as e:print('retry',a,b,k,e,flush=True)
 raise RuntimeError(a)
with concurrent.futures.ThreadPoolExecutor(16) as ex:list(ex.map(part,pieces))
with (root/f'{s}.tsv.gz').open('wb') as out:
 for a,b in pieces:
  pp=root/f'{s}.part.{a}';out.write(pp.read_bytes());pp.unlink()
