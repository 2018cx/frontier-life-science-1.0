import sys; sys.path.insert(0,'/app/analysis')
import netutil; netutil.install()
import requests, os, json, time
from concurrent.futures import ThreadPoolExecutor
ena=json.load(open("/app/analysis/GSE140385_ena.json"))
URL={}
for srx,d in ena.items():
    row=d[0]; acc=row["run_accession"]
    URL[acc]=["https://"+u for u in row["fastq_ftp"].split(";")]
TARGET={"SRR10446448":800,"SRR10446449":800,"SRR10446450":800,
        "SRR10446444":400,"SRR10446445":400,"SRR10446446":400,"SRR10446447":400}
CHUNK=8*1024*1024
UA={"User-Agent":"Mozilla/5.0"}
def fetch_chunk(url,start,end,path):
    for attempt in range(6):
        try:
            r=requests.get(url,headers={**UA,"Range":f"bytes={start}-{end}"},timeout=(30,120))
            if r.status_code in (200,206) and len(r.content)==end-start+1:
                with open(path,"r+b") as f:
                    f.seek(start); f.write(r.content)
                return len(r.content)
        except Exception: pass
        time.sleep(2+3*attempt)
    raise RuntimeError(f"chunk failed {url} {start}-{end}")
def do(acc,mate,mb):
    url=URL[acc][mate-1]; path=f"/app/analysis/reads/{acc}_{mate}.fastq.gz"
    have=os.path.getsize(path) if os.path.exists(path) else 0
    total=mb*1024*1024
    if have>=total:
        print("have",path,have,flush=True); return
    with open(path,"r+b") as f: f.truncate(total)
    chunks=[(s,min(s+CHUNK,total)-1) for s in range(have,total,CHUNK)]
    with ThreadPoolExecutor(max_workers=6) as ex:
        for fu in [ex.submit(fetch_chunk,url,s,e,path) for s,e in chunks]:
            fu.result()
    print("done",path,os.path.getsize(path),flush=True)
jobs=[(acc,m,mb) for acc,mb in TARGET.items() for m in (1,2)]
with ThreadPoolExecutor(max_workers=2) as ex:
    list(ex.map(lambda a: do(*a), jobs))
print("ALL DONE",flush=True)
