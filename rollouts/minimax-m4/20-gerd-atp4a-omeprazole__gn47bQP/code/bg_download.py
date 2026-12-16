import sys, time; sys.path.insert(0,"/app/analysis")
from fetch import get
url, out = sys.argv[1], sys.argv[2]
t0=time.time(); n=0
r = get(url, stream=True, timeout=600)
r.raise_for_status()
with open(out,"wb") as f:
    for chunk in r.iter_content(1<<20):
        f.write(chunk); n += len(chunk)
        if n % (100<<20) < (1<<20):
            print(f"{n/1e6:.0f} MB {time.time()-t0:.0f}s", flush=True)
print("DONE", out, n, f"{time.time()-t0:.0f}s", flush=True)
