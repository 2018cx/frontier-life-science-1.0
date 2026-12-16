import concurrent.futures, os, requests, sys, time
import net; net.install()
url, size, out, chunk = sys.argv[1], int(sys.argv[2]), sys.argv[3], 3*1024*1024
ranges=[(a,min(a+chunk,size)-1) for a in range(0,size,chunk)]
os.makedirs(out+'.parts',exist_ok=True)
def get(ix):
 a,b=ranges[ix]; p=f'{out}.parts/{ix:04d}'
 if os.path.exists(p) and os.path.getsize(p)==b-a+1:return ix
 for attempt in range(10):
  try:
   r=requests.get(url,headers={'Range':f'bytes={a}-{b}'},timeout=(10,60))
   if r.status_code!=206 or len(r.content)!=b-a+1: raise OSError((r.status_code,len(r.content),b-a+1))
   open(p,'wb').write(r.content); return ix
  except Exception:
   time.sleep(1+attempt)
 raise RuntimeError(ix)
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
 for n,ix in enumerate(ex.map(get,range(len(ranges)))):
  if n%10==0: print(n,len(ranges),flush=True)
with open(out,'wb') as f:
 for ix in range(len(ranges)): f.write(open(f'{out}.parts/{ix:04d}','rb').read())
print(out,os.path.getsize(out))
