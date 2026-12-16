#!/usr/bin/env python3
"""Download a file with HTTP byte ranges and verify every chunk."""
import concurrent.futures as cf, pathlib, subprocess, sys, time
url, out, size = sys.argv[1], pathlib.Path(sys.argv[2]), int(sys.argv[3])
chunk = 8_000_000
ranges=[]
for i,start in enumerate(range(0,size,chunk)):
    end=min(size-1,start+chunk-1)
    ranges.append((i,start,end))
parts=out.parent/(out.name+'.parts'); parts.mkdir(exist_ok=True)
def get(r):
    i,start,end=r; p=parts/f'{i:05d}.part'; want=end-start+1
    for attempt in range(10):
        if p.exists() and p.stat().st_size==want: return i
        tmp=p.with_suffix('.tmp')
        subprocess.run(['/app/analysis/code/curl_doh.sh','--max-time','300','--retry','2','-r',f'{start}-{end}',url,'-o',str(tmp)],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
        if tmp.exists() and tmp.stat().st_size==want: tmp.replace(p); return i
        time.sleep(1+attempt)
    raise RuntimeError(f'failed range {start}-{end}')
with cf.ThreadPoolExecutor(max_workers=8) as ex:
    for i in ex.map(get,ranges): print(out.name,i,'/',len(ranges),flush=True)
with open(out,'wb') as w:
    for i,_,_ in ranges:
        with open(parts/f'{i:05d}.part','rb') as r: w.write(r.read())
if out.stat().st_size!=size: raise RuntimeError((out.stat().st_size,size))
print('DONE',out,out.stat().st_size,flush=True)
