import requests, concurrent.futures, os, sys, time
url=sys.argv[1]; out=sys.argv[2]; n=int(sys.argv[3]) if len(sys.argv)>3 else 4
r=requests.head(url); size=int(r.headers['content-length']); chunk=(size+n-1)//n

def get(i):
 time.sleep(i * 1.2)
 lo=i*chunk; hi=min(size-1,(i+1)*chunk-1); p=f'{out}.part{i:02d}'
 for attempt in range(4):
  try:
   rr=requests.get(url,headers={'Range':f'bytes={lo}-{hi}'},stream=True,timeout=(15,120)); rr.raise_for_status()
   if rr.status_code!=206: raise RuntimeError(f'status {rr.status_code}')
   done=0
   with open(p,'wb') as f:
    for b in rr.iter_content(1024*256):
     if b: f.write(b); done+=len(b)
   if done!=hi-lo+1: raise RuntimeError(f'size {done} expected {hi-lo+1}')
   print('done',i,done,flush=True); return p
  except Exception as e:
   print('retry',i,e,flush=True); time.sleep(8)
 raise RuntimeError('failed')

with concurrent.futures.ThreadPoolExecutor(n) as ex: ps=list(ex.map(get,range(n)))
with open(out,'wb') as w:
 for p in ps:
  with open(p,'rb') as f:
   while True:
    b=f.read(1024*1024)
    if not b: break
    w.write(b)
for p in ps: os.unlink(p)
print('complete',os.path.getsize(out),size)
