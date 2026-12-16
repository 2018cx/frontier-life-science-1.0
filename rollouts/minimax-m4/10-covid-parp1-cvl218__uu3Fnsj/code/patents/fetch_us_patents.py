#!/usr/bin/env python3
import concurrent.futures as cf
import json, pathlib, re, sys, time
sys.path.insert(0,'/app/analysis')
import netutil, requests
netutil.install()
out=pathlib.Path('/app/analysis/patents/us');out.mkdir(exist_ok=True)
ids=[]
for p in pathlib.Path('/app/analysis/chemical').glob('cid*_patent_ids.txt'):
    for line in p.read_text().splitlines():
        if line.startswith('US-'):
            raw = line.split('-', 1)[1]
            ids.append(re.sub(r'-(A1|B1|B2|A2)$', '', raw))
ids=sorted(set(ids))
def fetch(pid):
    path=out/(pid+'.pdf')
    if path.exists() and path.stat().st_size>10000: return pid,'cached',path.stat().st_size
    u='https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/'+pid
    try:
        r=requests.get(u,timeout=180)
        if r.status_code==200 and r.content[:4]==b'%PDF':
            path.write_bytes(r.content); return pid,r.status_code,len(r.content)
        return pid,r.status_code,len(r.content)
    except Exception as e: return pid,type(e).__name__,str(e)
with cf.ThreadPoolExecutor(max_workers=8) as ex:
    results=list(ex.map(fetch,ids))
print(json.dumps(results,indent=1))
