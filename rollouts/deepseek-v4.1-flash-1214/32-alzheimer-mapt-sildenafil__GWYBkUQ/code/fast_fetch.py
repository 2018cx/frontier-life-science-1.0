import sys,os,time,requests,math
from concurrent.futures import ThreadPoolExecutor,as_completed
sys.path.insert(0,'/app/analysis');import netpatch
u,out=sys.argv[1:3];bs=65536
r=requests.get(u,headers={'Range':'bytes=0-0'},timeout=30);r.raise_for_status();cr=r.headers.get('Content-Range','')
total=int(cr.rsplit('/',1)[1]) if '/' in cr else len(requests.get(u,timeout=120).content)
if os.path.exists(out) and os.path.getsize(out)==total: print('EXISTS',out,total);sys.exit()
print('TOTAL',total,flush=True)
def get(off):
 end=min(total-1,off+bs-1);want=end-off+1
 for a in range(12):
  try:
   rr=requests.get(u,headers={'Range':f'bytes={off}-{end}'},timeout=30)
   if rr.status_code==206 and len(rr.content)==want:return off,rr.content
  except:pass
  time.sleep(min(10,1+a))
 return off,None
n=math.ceil(total/bs); chunks={}
T=time.time()
with ThreadPoolExecutor(max_workers=12) as ex:
 futs={ex.submit(get,i*bs):i*bs for i in range(n)}
 for k,f in enumerate(as_completed(futs),1):
  off,c=f.result();
  if c is None:raise RuntimeError(f'failed chunk {off}')
  chunks[off]=c
  if k%50==0:print('chunks',k,'/',n,'elapsed',round(time.time()-T,1),flush=True)
with open(out,'wb') as f:
 for off in sorted(chunks):f.write(chunks[off])
print('DONE',out,os.path.getsize(out),'elapsed',round(time.time()-T,1),flush=True)
