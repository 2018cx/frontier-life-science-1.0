import sys,os,requests,concurrent.futures,time
sys.path.insert(0,os.path.dirname(__file__))
import dns_resolve
url=sys.argv[1]; out=sys.argv[2]; workers=int(sys.argv[3]) if len(sys.argv)>3 else 8
h=requests.head(url,timeout=30); h.raise_for_status(); total=int(h.headers['Content-Length'])
ranges=[]; chunk=(total+workers-1)//workers
for i in range(workers):
 a=i*chunk;b=min(total-1,(i+1)*chunk-1)
 if a<=b:ranges.append((i,a,b))
def get(z):
 i,a,b=z
 for tr in range(5):
  try:
   r=requests.get(url,headers={'Range':f'bytes={a}-{b}'},timeout=(20,120));r.raise_for_status()
   if len(r.content)!=b-a+1:raise IOError((len(r.content),b-a+1))
   with open(f'{out}.part{i}','wb') as f:f.write(r.content)
   return i,len(r.content)
  except Exception as e:
   if tr==4:raise
with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
 for x in concurrent.futures.as_completed([ex.submit(get,z) for z in ranges]): print('done',x,flush=True)
with open(out,'wb') as f:
 for i,a,b in ranges:
  with open(f'{out}.part{i}','rb') as g:
   while True:
    x=g.read(1<<20)
    if not x:break
    f.write(x)
for i,_,_ in ranges:os.unlink(f'{out}.part{i}')
print(total,os.path.getsize(out))
