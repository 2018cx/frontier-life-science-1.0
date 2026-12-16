import sys, os, time; sys.path.insert(0,'/app/analysis/code')
import net, requests
url=sys.argv[1]; out=sys.argv[2]
UA={"User-Agent":"Mozilla/5.0 research"}
t=time.time()
for attempt in range(20):
    have = os.path.getsize(out) if os.path.exists(out) else 0
    try:
        r = requests.get(url, headers={**UA, "Range":f"bytes={have}-"}, timeout=120, stream=True)
        if r.status_code not in (200,206):
            print("bad status", r.status_code, flush=True); time.sleep(10); continue
        if r.status_code==200:  # server ignored range
            have=0; mode="wb"
        else: mode="ab"
        total = int(r.headers.get("Content-Length",0)) + have
        with open(out, mode) as f:
            for chunk in r.iter_content(1<<20):
                f.write(chunk); have+=len(chunk)
        print(f"attempt {attempt}: now {have}/{total} bytes", flush=True)
        if have >= total: break
    except Exception as e:
        print("retry after", type(e).__name__, str(e)[:100], flush=True)
        net._CACHE.clear(); time.sleep(5)
print(f"done {out} {os.path.getsize(out)} bytes in {time.time()-t:.0f}s", flush=True)
