#!/usr/bin/env python3
import argparse,concurrent.futures,os,subprocess,sys,time
sys.path.insert(0,'/app/analysis'); import fetch_url
ap=argparse.ArgumentParser();ap.add_argument('url');ap.add_argument('-o',required=True);ap.add_argument('-j',type=int,default=8);ap.add_argument('--chunk',type=int,default=1000000);ap.add_argument('--timeout',type=int,default=180)
a=ap.parse_args(); host=a.url.split('/')[2]; ip=fetch_url.dns_a(host)
base=['curl','-fsSL','--connect-timeout','20','--max-time',str(a.timeout),'--resolve',f'{host}:443:{ip}','-A','research-analysis/1.0']
h=subprocess.check_output(base+['-I',a.url],text=True)
cl=None
for line in h.splitlines():
 if line.lower().startswith('content-length:'):cl=int(line.split(':')[1])
if not cl:raise SystemExit('no content length')
def get_chunk(job):
 i,start,end=job;p=f'{a.o}.part{i:04d}';want=end-start+1
 for attempt in range(5):
  if os.path.exists(p) and os.path.getsize(p)==want:return p
  subprocess.run(base+['--retry','3','--range',f'{start}-{end}',a.url,'-o',p])
  if os.path.exists(p) and os.path.getsize(p)==want:return p
  time.sleep(2)
 raise RuntimeError(f'part {i} size {os.path.getsize(p) if os.path.exists(p) else 0}/{want}')
jobs=[(i,s,min(cl-1,s+a.chunk-1)) for i,s in enumerate(range(0,cl,a.chunk))]
parts=[]
with concurrent.futures.ThreadPoolExecutor(max_workers=a.j) as ex:
 futs=[ex.submit(get_chunk,j) for j in jobs]
 for f in concurrent.futures.as_completed(futs):parts.append(f.result())
with open(a.o,'wb') as out:
 for p in sorted(parts):out.write(open(p,'rb').read());os.unlink(p)
if os.path.getsize(a.o)!=cl:raise SystemExit(f'size {os.path.getsize(a.o)} != {cl}')
print(a.o,cl)
