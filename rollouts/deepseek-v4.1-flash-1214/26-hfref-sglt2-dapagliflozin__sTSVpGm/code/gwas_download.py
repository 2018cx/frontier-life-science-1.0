#!/usr/bin/env python3
"""Stream only chromosome 16 records from GWAS summary statistics using curl and HTTP Range windows."""
import subprocess,os,time
from pathlib import Path
OUT=Path('/app/data/raw/gwas');OUT.mkdir(parents=True,exist_ok=True)
BASE='http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/'
items={
'GCST90654628':'GCST90654001-GCST90655000/GCST90654628/GCST90654628.tsv',
'GCST90654629':'GCST90654001-GCST90655000/GCST90654629/GCST90654629.tsv',
'GCST90654630':'GCST90654001-GCST90655000/GCST90654630/GCST90654630.tsv',
'GCST90728698':'GCST90728001-GCST90729000/GCST90728698/GCST90728698.tsv.gz',
'GCST90728697':'GCST90728001-GCST90729000/GCST90728697/GCST90728697.tsv.gz',
'GCST90728696':'GCST90728001-GCST90729000/GCST90728696/GCST90728696.tsv.gz',
'GCST90728695':'GCST90728001-GCST90729000/GCST90728695/GCST90728695.tsv.gz'}
def getrange(url,st,en):
 cmd=['curl','-sS','--fail','--connect-timeout','10','--max-time','90','--resolve','ftp.ebi.ac.uk:80:193.62.193.165','-r',f'{st}-{en}',url]
 for a in range(5):
  p=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
  if p.returncode==0 and len(p.stdout)==en-st+1:return p.stdout
  print('RETRY',url.split('/')[-1],st,len(p.stdout),p.stderr[-80:],flush=True);time.sleep(1)
 raise RuntimeError('range failed')
def run(acc,rel):
 url=BASE+rel;h=subprocess.check_output(['curl','-sSI','--connect-timeout','10','--resolve','ftp.ebi.ac.uk:80:193.62.193.165',url]).decode()
 size=int([l.split(':')[1] for l in h.splitlines() if l.lower().startswith('content-length:')][0]);gzip=rel.endswith('.gz')
 print('START',acc,size,flush=True)
 # scan 16MB windows, decompress gzip independently if needed, retain records with chr16 or position in 16Mb window until end
 chr16_start=None; chr17_start=None
 for st in range(0,size,16*1024*1024):
  en=min(size-1,st+16*1024*1024-1);b=getrange(url,st,en)
  if gzip:
   # gzip range cannot be decompressed without seed; use zcat only on contiguous full file impossible.
   # fallback: compressed files treated separately later
   break
  lines=b.splitlines(keepends=True)
  for i,l in enumerate(lines):
   if l.startswith(b'16\t') and chr16_start is None: chr16_start=st+i-len(l)+0
   if l.startswith(b'17\t'):
    # derive absolute boundary via record offsets
    chr17_start=st+sum(len(x) for x in lines[:i])
  if chr16_start is not None: print('chr16 found at/around',chr16_start,flush=True)
  if chr17_start is not None: print('chr17 at',chr17_start,flush=True);break
 print('done scan',acc,size,flush=True)
if __name__=='__main__':
 for acc,rel in list(items.items())[:1]:
  if not rel.endswith('.gz'):run(acc,rel)
