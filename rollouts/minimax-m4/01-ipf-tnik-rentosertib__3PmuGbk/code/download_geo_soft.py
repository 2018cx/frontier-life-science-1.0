#!/usr/bin/env python3
"""Download GEO family SOFT metadata for a list of accessions."""
import sys, os, time, requests
root='/app/data/raw/geo'
os.makedirs(root,exist_ok=True)
for acc in sys.argv[1:]:
    if not acc.startswith('GSE'): raise SystemExit('expected GSE')
    stub=acc[:-3]+'nnn' if len(acc)>6 else acc[:-2]+'nnn'
    url=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{acc}/soft/{acc}_family.soft.gz'
    dest=os.path.join(root,acc+'_family.soft.gz')
    if not os.path.exists(dest):
        r=requests.get(url,timeout=120); r.raise_for_status(); open(dest,'wb').write(r.content)
    print(acc,os.path.getsize(dest),url)
    time.sleep(.2)
