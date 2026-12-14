import json, os, sys, time, urllib.request, ssl
from concurrent.futures import ThreadPoolExecutor, as_completed
study, flist_json, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
workers = int(sys.argv[4]) if len(sys.argv)>4 else 4
items = json.load(open(flist_json))
sizemap = {it["path"]: int(it.get("Size") or 0) for it in items}
files = [it["path"] for it in items if it["path"].endswith(".txt") and not it["path"].endswith("_sample_table.txt")]
os.makedirs(outdir, exist_ok=True)
ctx = ssl.create_default_context()
def fetch(name):
    dest = os.path.join(outdir, name)
    exp = sizemap.get(name, 0)
    if os.path.exists(dest) and (exp==0 or os.path.getsize(dest)==exp):
        return name, "skip", 0
    url = f"https://www.ebi.ac.uk/biostudies/files/{study}/{name}"
    last=""
    for attempt in range(7):
        try:
            req = urllib.request.Request(url, headers={"User-Agent":"curl/8 research"})
            with urllib.request.urlopen(req, timeout=180, context=ctx) as r, open(dest+".tmp","wb") as f:
                while True:
                    b = r.read(1<<20)
                    if not b: break
                    f.write(b)
            if exp and os.path.getsize(dest+".tmp")!=exp:
                raise IOError(f"size mismatch {os.path.getsize(dest+'.tmp')}!={exp}")
            os.rename(dest+".tmp", dest)
            return name, "ok", attempt
        except Exception as e:
            last=repr(e); time.sleep(2+attempt*3)
    return name, "FAIL:"+last, -1
done=0; fail=[]
with ThreadPoolExecutor(max_workers=workers) as ex:
    futs = {ex.submit(fetch, n): n for n in files}
    for fu in as_completed(futs):
        name, status, att = fu.result()
        done += 1
        if status.startswith("FAIL"): fail.append((name,status))
        if done % 10 == 0 or status.startswith("FAIL"):
            print(f"{done}/{len(files)} last={status} {name} attempts={att}", flush=True)
print("DONE", done, "failures", len(fail), flush=True)
for f in fail: print("FAILED", f, flush=True)
EOF"
setsid nohup python3 downloader.py E-GEOD-47460 gse47460_allfiles.json raw47460 4 > dl47460.log 2>&1 & echo "47460 pid $!"
# 27156 file list: regenerate with proper structure
python3 - <<'EOF'
import json
d=json.load(open('gse27156_files.json'))
json.dump(d['items'], open('gse27156_items.json','w'))
