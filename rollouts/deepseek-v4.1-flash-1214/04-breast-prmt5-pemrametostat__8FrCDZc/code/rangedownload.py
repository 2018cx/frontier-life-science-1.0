import sys,os,time,concurrent.futures,threading
sys.path.insert(0,'/app/analysis');import netget,requests
src,dst=sys.argv[1],sys.argv[2]
workers=int(sys.argv[3]) if len(sys.argv)>3 else 16
chunk=int(sys.argv[4]) if len(sys.argv)>4 else 16*1024*1024
os.makedirs(os.path.dirname(dst),exist_ok=True)
r=requests.get(src,headers={'Range':'bytes=0-0'},timeout=60)
r.raise_for_status(); total=int(r.headers['Content-Range'].split('/')[-1]);r.close()
print('total',total,'workers',workers,flush=True)
with open(dst+'.part','wb') as f:f.truncate(total)
lock=threading.Lock();done=0;t=time.time()
def get_range(start,end):
 for attempt in range(5):
  try:
   r=requests.get(src,headers={'Range':f'bytes={start}-{end}'},timeout=(30,180))
   r.raise_for_status();data=r.content
   if len(data)!=end-start+1: raise IOError((len(data),end-start+1))
   fd=os.open(dst+'.part',os.O_WRONLY);os.pwrite(fd,data,start);os.close(fd);return len(data)
  except Exception:
   if attempt==4:raise
chunks=[(s,min(s+chunk-1,total-1)) for s in range(0,total,chunk)]
with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
 futs={ex.submit(get_range,*c):c for c in chunks}
 for i,fu in enumerate(concurrent.futures.as_completed(futs),1):
  done+=fu.result()
  if i%max(1,len(chunks)//10)==0: print(f'{i}/{len(chunks)} {done/1e6:.0f} MB {done/1e6/(time.time()-t):.1f} MB/s',flush=True)
os.rename(dst+'.part',dst)
print('done',total,round(time.time()-t,1),'s',round(total/1e6/(time.time()-t),1),'MB/s')
