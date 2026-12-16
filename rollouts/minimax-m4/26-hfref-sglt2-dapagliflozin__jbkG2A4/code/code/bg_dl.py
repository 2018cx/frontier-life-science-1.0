import sys, os, time; sys.path.insert(0,'/app/analysis/code')
from fetch2 import get
url=sys.argv[1]; out=sys.argv[2]
t=time.time()
r = get(url, tries=6, timeout=1800, headers={"User-Agent":"research"}, stream=True)
n=0
with open(out,"wb") as f:
    for chunk in r.iter_content(1<<20):
        f.write(chunk); n+=len(chunk)
print(f"done {out} {n} bytes in {time.time()-t:.0f}s", flush=True)
