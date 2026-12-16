import json, subprocess, os, sys, tarfile
from concurrent.futures import ThreadPoolExecutor
os.chdir("/app/data/raw/gdc")
def get(i):
    fn=f"batch_{i:02d}.json.tgz"
    if os.path.exists(fn+".ok"): return fn
    for attempt in range(6):
        rc=subprocess.run(["curl","-sS","--max-time","7200","-X","POST","-H","Content-Type: application/json","-d","@"+f"batch_{i:02d}.json","https://api.gdc.cancer.gov/data","-o",fn+".part"]).returncode
        if rc==0 and os.path.getsize(fn+".part")>1000:
            os.replace(fn+".part",fn); open(fn+".ok","w").close(); return fn
    return "FAIL "+fn
idx=sorted(int(f[6:8]) for f in os.listdir(".") if f.startswith("batch_") and f.endswith(".json"))
with ThreadPoolExecutor(6) as ex:
    for r in ex.map(get, idx): print(r, flush=True)
os.makedirs("star_counts",exist_ok=True)
for i in idx:
    fn=f"batch_{i:02d}.json.tgz"
    if os.path.exists(fn+".ok"):
        with tarfile.open(fn) as t:
            for m in t:
                if m.isfile(): m.name=os.path.basename(m.name); t.extract(m,"star_counts")
print("EXTRACTED",len(os.listdir("star_counts")),flush=True); print("ALLDONE",flush=True)
