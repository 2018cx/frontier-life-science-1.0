"""Resumable downloader (HTTP Range) with retries."""
import sys, os, time; sys.path.insert(0,"/app/analysis")
from fetch import get
url, out = sys.argv[1], sys.argv[2]
for attempt in range(40):
    have = os.path.getsize(out) if os.path.exists(out) else 0
    r = get(url, headers={"Range": f"bytes={have}-"}, stream=True, timeout=300, retries=2)
    if r.status_code not in (200, 206):
        print("status", r.status_code); time.sleep(5); continue
    total = int(r.headers.get("Content-Range","0-0/0").split("/")[-1]) if r.status_code==206 else int(r.headers.get("Content-Length",0))
    mode = "ab" if (r.status_code==206 and have>0) else "wb"
    with open(out, mode) as f:
        try:
            for chunk in r.iter_content(1<<20):
                f.write(chunk)
        except Exception as e:
            print("partial:", type(e).__name__, str(e)[:100], "have", os.path.getsize(out), "/", total, flush=True)
            time.sleep(3); continue
    have = os.path.getsize(out)
    print(f"attempt {attempt}: have {have} / {total}", flush=True)
    if have >= total:
        print("DONE", out, have, flush=True); break
    time.sleep(2)
