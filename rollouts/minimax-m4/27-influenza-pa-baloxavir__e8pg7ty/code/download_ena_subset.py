#!/usr/bin/env python3
import json,sys,os,time,requests,re
from concurrent.futures import ThreadPoolExecutor,as_completed
sys.path.insert(0,os.path.dirname(__file__)); import netutil
study=sys.argv[1]; outdir=sys.argv[2]; mode=sys.argv[3]
rows=json.load(open(f'ena/metadata/{study}_read_runs.json'))
if mode=='multi_r1':
    groups={}
    for r in rows:
        m=re.match(r'^(.*?)-(\d+)$',r['sample_alias'])
        if m:groups.setdefault(m.group(1),[]).append(r)
    rows=[r for g in groups.values() if len(g)>1 for r in g]
    mates=[0]
else: mates=[0,1]
jobs=[]
for r in rows:
    urls=r['fastq_ftp'].split(';')
    for i in mates:
        if i<len(urls) and urls[i]:jobs.append((r['run_accession'],'https://'+urls[i],os.path.join(outdir,os.path.basename(urls[i]))))
def fetch(job):
    acc,url,out=job
    if os.path.exists(out) and os.path.getsize(out)>0:return out,'cached',os.path.getsize(out)
    last=None
    for attempt in range(8):
        try:
            with requests.get(url,stream=True,timeout=(30,180)) as r:
                r.raise_for_status();tmp=out+'.part';n=0
                with open(tmp,'wb') as f:
                    for c in r.iter_content(1<<20):
                        if c:f.write(c);n+=len(c)
                os.replace(tmp,out);return out,'downloaded',n
        except Exception as e:last=e;time.sleep(1.5*(attempt+1))
    raise RuntimeError(f'{url}: {last!r}')
os.makedirs(outdir,exist_ok=True);done=0
with ThreadPoolExecutor(max_workers=8) as ex:
    futs=[ex.submit(fetch,j) for j in jobs]
    for f in as_completed(futs):
        o,s,n=f.result();done+=1
        if done%20==0 or done==len(jobs):print(done,len(jobs),o,s,n,flush=True)
