import requests,os,time,concurrent.futures,sys
url=sys.argv[1]; out=sys.argv[2]; nthreads=int(sys.argv[3]) if len(sys.argv)>3 else 16
head=requests.head(url,timeout=30); total=int(head.headers['Content-Length']); chunk=2*1024*1024
ranges=[(i,min(i+chunk-1,total-1)) for i in range(0,total,chunk)]
with open(out,'wb') as f: f.truncate(total)
def get(rg):
 i,j=rg
 for k in range(8):
  try:
   r=requests.get(url,headers={'Range':f'bytes={i}-{j}'},timeout=(20,180))
   b=r.content
   if r.status_code==206 and len(b)==j-i+1:
    with open(out,'r+b') as f: f.seek(i); f.write(b)
    return len(b)
  except Exception: time.sleep(2)
 raise RuntimeError(rg)
done=0; t=time.time()
with concurrent.futures.ThreadPoolExecutor(nthreads) as ex:
 for n in ex.map(get,ranges):
  done+=n
  if done//(20*1024*1024) != (done-n)//(20*1024*1024): print(f'{done/(1024**2):.0f}/{total/(1024**2):.0f} MB {done/(time.time()-t)/1024:.0f} KB/s',flush=True)
print('complete',done,total)
