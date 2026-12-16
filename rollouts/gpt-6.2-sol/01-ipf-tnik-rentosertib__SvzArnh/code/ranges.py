from pathlib import Path
import requests, concurrent.futures as cf, time,sys
exec(Path('/app/analysis/fetch.py').read_text().split('def f(kv):')[0])
urls={k:v for k,v in urls.items() if v.startswith(ftp)}
if len(sys.argv)>1: urls={k:v for k,v in urls.items() if k in sys.argv[1:]}
SZ=4000000
pool=cf.ThreadPoolExecutor(28)
def get(url,first,last):
 for a in range(4):
  try:
   r=requests.get(url,headers={'Range':f'bytes={first}-{last}'},timeout=45)
   if r.status_code==206:
    value=r.headers['Content-Range']; s,e=map(int,value.split()[1].split('/')[0].split('-')); size=int(value.split('/')[-1]); assert (s,e)==(first,min(last,size-1)),(first,last,value); assert len(r.content)==e-s+1
    return r.content,size
   if r.ok and first==0: return r.content,len(r.content)
   if r.status_code==404: raise FileNotFoundError(url)
   err=f'{r.status_code} {r.text[:120]}'
  except FileNotFoundError:raise
  except Exception as e:err=repr(e)
  time.sleep(a*.4)
 raise RuntimeError((url,first,last,err))
def whole(kv):
 k,v=kv
 try:
  first,n=get(v,0,SZ-1); print(k,n,flush=True)
  jobs=[pool.submit(get,v,i,i+SZ-1) for i in range(SZ,n,SZ)]
  with (out/(k+'.part')).open('wb') as w:
   w.write(first)
   for job in jobs:w.write(job.result()[0])
  (out/(k+'.part')).rename(out/k); print('done',k,flush=True)
 except Exception as e:print(k,repr(e),flush=True)
list(cf.ThreadPoolExecutor().map(whole,urls.items()))
