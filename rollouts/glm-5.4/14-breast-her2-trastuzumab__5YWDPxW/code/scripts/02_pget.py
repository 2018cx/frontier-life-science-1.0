import sys,os,subprocess
from concurrent.futures import ThreadPoolExecutor
url,out,n=sys.argv[3],sys.argv[1],int(sys.argv[2])
size=int(sys.argv[4])
print("size",size,flush=True)
step=(size+n-1)//n
def get(i):
    a,b=i*step,min(size,(i+1)*step-1); part=f"{out}.p{i}"
    if os.path.exists(part) and os.path.getsize(part)==b-a+1: return i
    for t in range(8):
        rc=subprocess.run(["curl","-sS","-L","--max-time","1800","-r",f"{a}-{b}","-o",part,url]).returncode
        if rc==0 and os.path.exists(part) and os.path.getsize(part)==b-a+1: return i
    raise SystemExit(f"part {i} failed")
with ThreadPoolExecutor(24) as ex: list(ex.map(get,range(n)))
with open(out,"wb") as w:
    for i in range(n):
        with open(f"{out}.p{i}","rb") as r:
            while True:
                b=r.read(1<<24)
                if not b: break
                w.write(b)
        os.remove(f"{out}.p{i}")
print("done",out,os.path.getsize(out),flush=True)
