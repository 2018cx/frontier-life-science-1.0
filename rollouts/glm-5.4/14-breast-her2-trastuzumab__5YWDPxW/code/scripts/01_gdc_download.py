import json, subprocess, time, sys, tarfile, os
os.chdir("/app/data/raw/gdc")
ids=[h["file_id"] for h in json.load(open("expr_files.json"))]
for i in range(0,len(ids),150):
    b={"ids":ids[i:i+150]}; fn=f"batch_{i//150:02d}.json"; json.dump(b,open(fn,"w"))
    if os.path.exists(fn+".tgz") and os.path.getsize(fn+".tgz")>1000: continue
    for attempt in range(5):
        rc=subprocess.run(["curl","-sS","--max-time","3600","-X","POST","-H","Content-Type: application/json","-d","@"+fn,"https://api.gdc.cancer.gov/data","-o",fn+".tgz"]).returncode
        if rc==0 and os.path.getsize(fn+".tgz")>1000: break
        time.sleep(10)
    print(fn,"done",os.path.getsize(fn+".tgz"),time.strftime("%H:%M:%S"),flush=True)
# extract
for i in range(0,len(ids),150):
    fn=f"batch_{i//150:02d}.json.tgz"
    with tarfile.open(fn) as t:
        for m in t:
            if m.isfile():
                m.name=os.path.basename(m.name); t.extract(m,"star_counts")
print("EXTRACTED",len(os.listdir("star_counts")),flush=True)
print("ALLDONE",flush=True)
