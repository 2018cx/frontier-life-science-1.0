import sys,os,requests,concurrent.futures,time
sys.path.insert(0,os.path.dirname(__file__));import dns_resolve
url,out=sys.argv[1:3]; chunk=int(sys.argv[3]); workers=int(sys.argv[4])
total=os.path.getsize(out)
tasks=[]
with open(out,'rb') as f:
 for a in range(0,total,chunk):
  b=min(total,a+chunk);f.seek(a);x=f.read(b-a)
  if not any(x):tasks.append((a,b-1))
print('missing',len(tasks),'total',total,flush=True)
def one(z):
 a,b=z
 for k in range(15):
  try:
   r=requests.get(url,headers={'Range':f'bytes={a}-{b}'},timeout=30);r.raise_for_status()
   if len(r.content)!=b-a+1:raise IOError((len(r.content),b-a+1))
   with open(out,'r+b') as f:f.seek(a);f.write(r.content)
   return True
  except Exception:
   time.sleep(min(20,1.5*(k+1)))
 raise RuntimeError((a,b))
with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:list(ex.map(one,tasks))
print('complete')
