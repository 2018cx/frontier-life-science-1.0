import sys,os,time,requests,math,concurrent.futures
sys.path.insert(0,'/app/analysis');import netpatch
url,out=sys.argv[1:3];bs=65536
def req(h,timeout=30):
 for a in range(10):
  try:return requests.get(url,headers=h,timeout=timeout)
  except:time.sleep(min(8,1+a))
raise RuntimeError('request failed')
r=req({'Range':'bytes=0-0'});cr=r.headers.get('Content-Range','')
if '/' not in cr:
 r=req({});open(out,'wb').write(r.content);print(out,len(r.content));sys.exit()
total=int(cr.rsplit('/',1)[1]);print('TOTAL',total,flush=True)
if os.path.exists(out) and os.path.getsize(out)==total: print('EXISTS');sys.exit()
def get(off):
 end=min(total-1,off+bs-1); want=end-off+1
 for a in range(10):
  try:
   rr=requests.get(url,headers={'Range':f'bytes={off}-{end}'},timeout=30)
   if rr.status_code==206 and len(rr.content)==want:return off,rr.content
  except:pass
  time.sleep(min(8,1+a))
 return off,None
n=math.ceil(total/bs); chunks={};T=time.time()
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
 fs=[ex.submit(get,i*bs) for i in range(n)]
 for k,f in enumerate(concurrent.futures.as_completed(fs),1):
  off,c=f.result()
  if c is None:raise RuntimeError('chunk failed')
  chunks[off]=c
  if k%50==0:print('chunks',k,'/',n,flush=True)
with open(out,'wb') as f:
 for off in sorted(chunks):f.write(chunks[off])
print('DONE',out,os.path.getsize(out),round(time.time()-T,1),flush=True)
