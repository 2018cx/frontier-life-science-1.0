#!/usr/bin/env python3
import sys,time
sys.path.insert(0,'/app/analysis');import dnsfix;dnsfix.install();import requests
from pathlib import Path
out=Path('/app/data/raw/gwas');out.mkdir(parents=True,exist_ok=True)
base='http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/'
items=[
('GCST90654628', 'GCST90654001-GCST90655000/GCST90654628/GCST90654628.tsv'),
('GCST90654629', 'GCST90654001-GCST90655000/GCST90654629/GCST90654629.tsv'),
('GCST90654630', 'GCST90654001-GCST90655000/GCST90654630/GCST90654630.tsv'),
('GCST90728698', 'GCST90728001-GCST90729000/GCST90728698/GCST90728698.tsv.gz'),
('GCST90728697', 'GCST90728001-GCST90729000/GCST90728697/GCST90728697.tsv.gz'),
('GCST90728696', 'GCST90728001-GCST90729000/GCST90728696/GCST90728696.tsv.gz'),
('GCST90728695', 'GCST90728001-GCST90729000/GCST90728695/GCST90728695.tsv.gz'),
]
for acc,rel in items:
 p=out/(acc+('.tsv' if rel.endswith('.tsv') else '.tsv.gz'))
 if p.exists() and p.stat().st_size>1000: print('SKIP',p,p.stat().st_size);continue
 for a in range(5):
  try:
   print('GET',acc,flush=True)
   with requests.get(base+rel,stream=True,timeout=(15,60)) as r:
    print(r.status_code,r.headers.get('content-length'),flush=True);r.raise_for_status()
    with open(p,'wb') as f:
     for c in r.iter_content(1024*1024):f.write(c)
   print('DONE',p,p.stat().st_size,flush=True);break
  except Exception as e: print('FAIL',acc,a,type(e).__name__,e,flush=True);time.sleep(2)
