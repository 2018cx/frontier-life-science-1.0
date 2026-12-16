import sys,os,requests,time
from concurrent.futures import ThreadPoolExecutor,as_completed
sys.path.insert(0,'/app/analysis');import net;net.install()
url,out=sys.argv[1:3]; size=int(sys.argv[3]); chunk=8*1024*1024
parts=[]
def getpart(i,a,b):
 p=f'{out}.part.{i}'
 for attempt in range(5):
  try:
   r=requests.get(url,headers={'Range':f'bytes={a}-{b}'},timeout=(20,90));r.raise_for_status()
   if len(r.content)!=b-a+1:raise ValueError((len(r.content),b-a+1))
   open(p,'wb').write(r.content);return i,len(r.content)
  except Exception as e:
   if attempt==4:raise
   time.sleep(2**attempt)
with ThreadPoolExecutor(max_workers=10) as ex:
 fs=[]
 for i,a in enumerate(range(0,size,chunk)):
  b=min(a+chunk-1,size-1);parts.append(f'{out}.part.{i}');fs.append(ex.submit(getpart,i,a,b))
 for n,f in enumerate(as_completed(fs),1):
  f.result()
  if n%5==0 or n==len(fs):print('parts',n,'/',len(fs),flush=True)
with open(out,'wb') as w:
 for p in parts:
  with open(p,'rb') as r:
   while True:
    z=r.read(1024*1024)
    if not z:break
    w.write(z)
  os.remove(p)
print('complete',os.path.getsize(out))
