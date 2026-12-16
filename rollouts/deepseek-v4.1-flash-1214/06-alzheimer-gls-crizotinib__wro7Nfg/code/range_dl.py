import requests,net,concurrent.futures,sys,time,os
u,out=sys.argv[1:3]; n=int(sys.argv[3]) if len(sys.argv)>3 else 16
h=requests.head(u,timeout=30);size=int(h.headers['Content-Length'])
open(out,'wb').truncate(size)
ranges=[(i*size//n,(i+1)*size//n-1) for i in range(n)]
def f(ab):
 a,b=ab
 for attempt in range(6):
  try:
   r=requests.get(u,headers={'Range':f'bytes={a}-{b}'},stream=True,timeout=(30,120));r.raise_for_status()
   pos=a;fobj=open(out,'r+b')
   for chunk in r.iter_content(256*1024):
    if chunk:fobj.seek(pos);fobj.write(chunk);pos+=len(chunk)
   fobj.close()
   if pos==b+1:return a,b,pos-a
   raise IOError((pos,b))
  except Exception as e:
   if attempt==5:raise
   time.sleep(2**attempt)
t=time.time()
with concurrent.futures.ThreadPoolExecutor(max_workers=n) as ex:
 for x in ex.map(f,ranges):pass
print(out,size,round(time.time()-t,1))
