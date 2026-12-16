import sys; sys.path.insert(0,'/app/analysis')
import netutil; netutil.install()
import requests, os, json
ena=json.load(open("/app/analysis/GSE140385_ena.json"))
MB=int(sys.argv[1]) if len(sys.argv)>1 else 120
meta={}
for srx,d in ena.items():
    row=d[0]
    urls=row["fastq_ftp"].split(";")
    acc=row["run_accession"]
    meta[srx]={"run":acc,"sample_alias":row["sample_alias"],"urls":urls}
    for i,u in enumerate(urls,1):
        out=f"/app/analysis/reads/{acc}_{i}.fastq.gz"
        if os.path.exists(out) and os.path.getsize(out)>=MB*1024*1024:
            print("skip",out); continue
        url="https://"+u
        n=MB*1024*1024
        r=requests.get(url,headers={"User-Agent":"Mozilla/5.0","Range":f"bytes=0-{n-1}"},stream=True,timeout=300)
        print(acc,i,r.status_code,r.headers.get("Content-Range"))
        with open(out,"wb") as f:
            for chunk in r.iter_content(1<<20):
                f.write(chunk)
        r.close()
        print("   wrote",out,os.path.getsize(out))
json.dump(meta,open("/app/analysis/reads/meta.json","w"),indent=1)
