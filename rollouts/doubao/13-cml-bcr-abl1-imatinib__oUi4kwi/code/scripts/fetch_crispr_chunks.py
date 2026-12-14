import os, time, requests
URL="https://ndownloader.figshare.com/files/46489063"
OUT="/app/analysis/data/depmap/CRISPRGeneEffect_full.csv"
CHUNK=4*1024*1024
s=requests.Session()
r=s.get(URL,headers={"Range":"bytes=0-0"},timeout=30)
cr=r.headers["Content-Range"]  # bytes 0-0/419330454
size=int(cr.split("/")[1])
print("size",size,flush=True)
have=os.path.getsize(OUT) if os.path.exists(OUT) else 0
with open(OUT,"ab" if have else "wb") as f:
    pos=have
    while pos<size:
        end=min(pos+CHUNK-1,size-1); ok=False
        for attempt in range(10):
            try:
                rr=s.get(URL,headers={"Range":f"bytes={pos}-{end}"},timeout=(20,180))
                if rr.status_code!=206: raise RuntimeError(f"HTTP {rr.status_code}")
                data=rr.content
                if len(data)!=(end-pos+1): raise RuntimeError(f"short {len(data)}")
                f.write(data); f.flush(); pos+=len(data); ok=True
                if pos%(32*1024*1024)<CHUNK: print(f"{pos/1e6:.0f}/{size/1e6:.0f} MB",flush=True)
                break
            except Exception as e:
                print("retry at",pos,"attempt",attempt,repr(e)[:80],flush=True); time.sleep(3)
        if not ok: raise SystemExit(f"failed at {pos}")
print("DONE",pos,flush=True)
