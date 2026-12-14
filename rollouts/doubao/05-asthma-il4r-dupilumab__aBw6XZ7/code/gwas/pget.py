import os, sys, time, requests
from concurrent.futures import ThreadPoolExecutor, as_completed
url, out = sys.argv[1], sys.argv[2]
CHUNK=32*1024*1024
r=requests.head(url, timeout=60); total=int(r.headers["content-length"])
print("total", total)
ranges=[(i, min(i+CHUNK-1,total-1)) for i in range(0,total,CHUNK)]
os.makedirs(out+".parts", exist_ok=True)
def get(ix, lo, hi):
    path=f"{out}.parts/{ix:04d}.part"
    if os.path.exists(path) and os.path.getsize(path)==hi-lo+1: return ix, True
    for attempt in range(8):
        try:
            with requests.get(url, headers={"Range":f"bytes={lo}-{hi}"}, stream=True, timeout=180) as resp:
                resp.raise_for_status()
                tmp=path+".tmp"
                with open(tmp,"wb") as fh:
                    for blk in resp.iter_content(1024*1024): fh.write(blk)
                if os.path.getsize(tmp)==hi-lo+1:
                    os.replace(tmp,path); return ix, True
        except Exception as e:
            time.sleep(2+attempt*2)
    return ix, False
t0=time.time(); done=0; failed=[]
with ThreadPoolExecutor(8) as ex:
    futs=[ex.submit(get,ix,lo,hi) for ix,(lo,hi) in enumerate(ranges)]
    for f in as_completed(futs):
        ix,ok=f.result(); done+=1
        if not ok: failed.append(ix)
        if done%4==0 or done==len(ranges):
            print(f"{done}/{len(ranges)} parts, {done*CHUNK/1e6:.0f}MB, {time.time()-t0:.0f}s", flush=True)
if failed: raise SystemExit(f"failed parts: {failed}")
with open(out,"wb") as w:
    for ix in range(len(ranges)):
        with open(f"{out}.parts/{ix:04d}.part","rb") as fh:
            while True:
                b=fh.read(8*1024*1024)
                if not b: break
                w.write(b)
print("assembled", out, os.path.getsize(out), "in", round(time.time()-t0), "s")
