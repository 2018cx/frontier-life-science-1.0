import net, requests, sys, os, time, hashlib
from concurrent.futures import ThreadPoolExecutor
H={'User-Agent':'curl/8.0'}
def get(url, out, md5=None):
    t=time.time()
    r=requests.get(url, headers=H, stream=True, timeout=600)
    r.raise_for_status()
    n=0; h=hashlib.md5()
    with open(out,'wb') as f:
        for chunk in r.iter_content(1<<20):
            f.write(chunk); n+=len(chunk); h.update(chunk)
    ok = (md5 is None) or (h.hexdigest()==md5)
    print(f"{os.path.basename(out):70s} {n/1e6:9.1f} MB  {time.time()-t:6.1f}s  md5ok={ok}", flush=True)
    return out
if __name__=='__main__':
    jobs=[]
    for line in open(sys.argv[1]):
        line=line.strip()
        if not line or line.startswith('#'): continue
        parts=line.split()
        url=parts[0]; out=os.path.join('data', parts[1])
        md5=parts[2] if len(parts)>2 else None
        jobs.append((url,out,md5))
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs=[ex.submit(get,*j) for j in jobs]
        for f in futs:
            try: f.result()
            except Exception as e: print('FAIL', e, flush=True)
