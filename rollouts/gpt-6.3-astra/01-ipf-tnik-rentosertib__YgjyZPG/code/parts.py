from fetch import *
from singlefetch_url import u
n=1076137992;step=8000000
def piece(i):
 end=min(n,i+step);f='part'+str(i)
 if os.path.exists(f) and os.stat(f).st_size==end-i:return
 for t in range(6):
  try:
   r=requests.get(u,headers={'Range':f'bytes={i}-{end-1}'},timeout=45);assert r.status_code==206 and len(r.content)==end-i;Path(f).write_bytes(r.content);return
  except Exception as e:print(i,str(e)[:65],flush=True)
with cf.ThreadPoolExecutor(5) as p:list(p.map(piece,range(104000000,n,step)))
