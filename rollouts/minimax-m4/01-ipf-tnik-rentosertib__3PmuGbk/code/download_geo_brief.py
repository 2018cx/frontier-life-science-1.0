#!/usr/bin/env python3
"""Download GEO series+sample metadata only (SOFT brief view), not processed matrices."""
import sys, os, requests
from concurrent.futures import ThreadPoolExecutor
root='/app/data/raw/geo'
os.makedirs(root,exist_ok=True)
def one(acc):
    dest=os.path.join(root,acc+'_brief.soft')
    if os.path.exists(dest) and os.path.getsize(dest)>0: return acc,os.path.getsize(dest),'cached'
    url=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=all&form=text&view=brief'
    r=requests.get(url,timeout=180); r.raise_for_status(); open(dest,'wb').write(r.content)
    return acc,len(r.content),'downloaded'
with ThreadPoolExecutor(max_workers=4) as ex:
    for row in ex.map(one,sys.argv[1:]): print(*row,flush=True)
