#!/usr/bin/env python3
import json,sys,os,time,requests
from concurrent.futures import ThreadPoolExecutor,as_completed
sys.path.insert(0,os.path.dirname(__file__)); import netutil
study=sys.argv[1]; outdir=sys.argv[2]
rows=json.load(open(f'ena/metadata/{study}_read_runs.json'))
jobs=[]
for r in rows:
    for url in r['fastq_ftp'].split(';'):
        if not url: continue
        jobs.append((r['run_accession'],'https://'+url,os.path.join(outdir,os.path.basename(url))))
def fetch(job):
    acc,url,out=job
    if os.path.exists(out) and os.path.getsize(out)>0:return out,'cached',os.path.getsize(out)
    last=None
    for attempt in range(8):
        try:
            with requests.get(url,stream=True,timeout=(30,180)) as r:
                r.raise_for_status(); tmp=out+'.part'; n=0
                with open(tmp,'wb') as f:
                    for c in r.iter_content(1<<20):
                        if c:f.write(c);n+=len(c)
                os.replace(tmp,out);return out,'downloaded',n
        except Exception as e:
            last=e;time.sleep(1.5*(attempt+1))
    raise RuntimeError(f'{url}: {last!r}')
os.makedirs(outdir,exist_ok=True); done=0
with ThreadPoolExecutor(max_workers=8) as ex:
    futs=[ex.submit(fetch,j) for j in jobs]
    for f in as_completed(futs):
        o,s,n=f.result();done+=1
        if done%10==0 or done==len(jobs):print(done,len(jobs),o,s,n,flush=True)
