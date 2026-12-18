import requests,sys,os,time
from concurrent.futures import ThreadPoolExecutor
fid,out,total,chunk,workers=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5])
url='https://ndownloader.figshare.com/files/'+fid
pos=os.path.getsize(out) if os.path.exists(out) else 0
ranges=[]
while pos<total:
 e=min(total-1,pos+chunk-1);ranges.append((pos,e));pos=e+1
def fetch(se):
 s,e=se
 for a in range(8):
  try:
   r=requests.get(url,headers={'Range':f'bytes={s}-{e}'},timeout=(15,60))
   if r.status_code==206 and len(r.content)==e-s+1:return r.content
  except Exception:pass
  time.sleep(1)
 raise RuntimeError(f'failed {s}-{e}')
t=time.time();done=0
with ThreadPoolExecutor(max_workers=workers) as ex:
 for i,b in enumerate(ex.map(fetch,ranges),1):
  with open(out,'ab') as f:f.write(b)
  done+=len(b)
  if i%10==0:print(done,'/',total-os.path.getsize(out)+done,'sec',round(time.time()-t,1),flush=True)
print('complete',os.path.getsize(out),round(time.time()-t,1))
