import sys; sys.path.insert(0,'/app/analysis')
import netutil; netutil.install()
import requests, os, json, time
from concurrent.futures import ThreadPoolExecutor
ena=json.load(open("/app/analysis/GSE140385_ena.json"))
SIZES={}   # run -> MB per mate
for srx,d in ena.items():
    row=d[0]; acc=row["run_accession"]; alias=row["sample_alias"]
    is_cml = alias in ("GSM4160407","GSM4160408","GSM4160409")
    SIZES[acc]=(200 if is_cml else 100)
CHUNK=8*1024*1024
UA={"User-Agent":"Mozilla/5.0"}
def fetch_chunk(url,start,end,path):
    for attempt in range(6):
        try:
            r=requests.get(url,headers={**UA,"Range":f"bytes={start}-{end}"},timeout=(30,90))
            if r.status_code in (200,206):
                data=r.content
                if len(data)==end-start+1:
                    with open(path,"r+b") as f:
                        f.seek(start); f.write(data)
                    return len(data)
        except Exception as e:
            pass
        time.sleep(2+3*attempt)
    raise RuntimeError(f"chunk failed {url} {start}-{end}")
def do_file(acc,mate,mb):
    url="https://"+[u for u in ena[[k for k,v in ena.items() if v[0]["run_accession"]==acc][0]][0]["fastq_ftp"].split(";")][mate-1]
    path=f"/app/analysis/reads/{acc}_{mate}.fastq.gz"
    total=mb*1024*1024
    if os.path.exists(path) and os.path.getsize(path)>=total:
        print("have",path,os.path.getsize(path),flush=True); return
    # preallocate
    with open(path,"wb") as f:
        f.truncate(total)
    chunks=[(s,min(s+CHUNK,total)-1) for s in range(0,total,CHUNK)]
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs=[ex.submit(fetch_chunk,url,s,e,path) for s,e in chunks]
        done=0
        for fu in futs:
            done+=fu.result()
    print("done",path,os.path.getsize(path),flush=True)
jobs=[]
for acc,mb in SIZES.items():
    for mate in (1,2):
        jobs.append((acc,mate,mb))
with ThreadPoolExecutor(max_workers=2) as ex:
    list(ex.map(lambda a: do_file(*a), jobs))
print("ALL DONE",flush=True)
