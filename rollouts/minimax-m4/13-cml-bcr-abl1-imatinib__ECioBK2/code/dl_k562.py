import sys; sys.path.insert(0,'/app/analysis')
import netutil; netutil.install()
import requests, os, time, json
from concurrent.futures import ThreadPoolExecutor
d=json.load(open("/app/analysis/K562_ena.json"))[0]
urls=["https://"+u for u in d["fastq_ftp"].split(";")]
MB=400; CHUNK=8*1024*1024
UA={"User-Agent":"Mozilla/5.0"}
def fetch_chunk(url,start,end,path):
    for a in range(6):
        try:
            r=requests.get(url,headers={**UA,"Range":f"bytes={start}-{end}"},timeout=(30,120))
            if r.status_code in (200,206) and len(r.content)==end-start+1:
                with open(path,"r+b") as f: f.seek(start); f.write(r.content)
                return
        except Exception: pass
        time.sleep(2+3*a)
    raise RuntimeError("chunk fail")
for i,u in enumerate(urls,1):
    path=f"/app/analysis/reads/K562_{i}.fastq.gz"; total=MB*1024*1024
    with open(path,"wb") as f: f.truncate(total)
    chunks=[(s,min(s+CHUNK,total)-1) for s in range(0,total,CHUNK)]
    with ThreadPoolExecutor(max_workers=6) as ex:
        list(ex.map(lambda c: fetch_chunk(u,c[0],c[1],path), chunks))
    print("done",path,os.path.getsize(path),flush=True)
