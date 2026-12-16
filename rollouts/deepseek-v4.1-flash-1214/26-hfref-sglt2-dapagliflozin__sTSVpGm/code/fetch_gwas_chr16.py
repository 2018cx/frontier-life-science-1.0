#!/usr/bin/env python3
import sys,time,os,concurrent.futures
sys.path.insert(0,'/app/analysis');import dnsfix;dnsfix.install();import requests
from pathlib import Path
out=Path('/app/data/raw/gwas');out.mkdir(parents=True,exist_ok=True)
items={
'GCST90654628':'http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90654001-GCST90655000/GCST90654628/GCST90654628.tsv',
'GCST90654629':'http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90654001-GCST90655000/GCST90654629/GCST90654629.tsv',
'GCST90654630':'http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90654001-GCST90655000/GCST90654630/GCST90654630.tsv',
'GCST90728698':'http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90728001-GCST90729000/GCST90728698/GCST90728698.tsv.gz',
'GCST90728697':'http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90728001-GCST90729000/GCST90728697/GCST90728697.tsv.gz',
'GCST90728696':'http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90728001-GCST90729000/GCST90728696/GCST90728696.tsv.gz',
'GCST90728695':'http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90728001-GCST90729000/GCST90728695/GCST90728695.tsv.gz'}

def get_range(url,start,end):
 h={'Range':f'bytes={start}-{end}','Accept-Encoding':'identity'}
 for attempt in range(8):
  try:
   with requests.get(url,headers=h,timeout=(15,30)) as r:
    if r.status_code not in (200,206): raise RuntimeError((r.status_code,r.text[:100]))
    b=r.content
    if len(b)==end-start+1:return b
    print('short',url.split('/')[-1],start,end,len(b),flush=True)
  except Exception as e:print('retry',url.split('/')[-1],start,type(e).__name__,str(e)[:80],flush=True)
  time.sleep(1)
 raise RuntimeError('range failed')

def fetch(acc,url):
 # discover size
 h=requests.head(url,timeout=20); size=int(h.headers['content-length']); chunk=8*1024*1024
 print('START',acc,size,flush=True)
 # download 32MB windows separately; retry only failed chunks and write sequentially
 p=out/(acc+'.chr16window')
 tmp=out/(acc+'.chr16window.part')
 with open(tmp,'wb') as f:
  for st in range(0,size,chunk):
   en=min(size-1,st+chunk-1)
   for a in range(12):
    try:
     with requests.get(url,headers={'Range':f'bytes={st}-{en}','Accept-Encoding':'identity'},timeout=(15,30)) as r:
      if r.status_code not in (200,206):raise RuntimeError('status '+str(r.status_code))
      b=r.content
     if len(b)==en-st+1:break
     raise RuntimeError('short '+str(len(b)))
    except Exception as e:
     print('retry',acc,st,a,type(e).__name__,str(e)[:50],flush=True);time.sleep(1)
   else: raise RuntimeError('chunk failed '+acc)
   f.write(b);f.flush()
   if st% (5*chunk)==0: print('PROG',acc,st,'/',size,flush=True)
 os.replace(tmp,p);print('DONE',acc,p.stat().st_size,flush=True)

with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
 fs=[ex.submit(fetch,k,v) for k,v in items.items()]
 for f in concurrent.futures.as_completed(fs): print('RESULT',f.result(),flush=True)
