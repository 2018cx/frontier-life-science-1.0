import requests,concurrent.futures,pathlib,sys,os,time,re
u='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136831/suppl/GSE136831_RawCounts_Sparse.mtx.gz'
p=pathlib.Path('/app/data/GSE136831.counts.gz'); n=2150633813; sz=int(sys.argv[1])*1000000 if len(sys.argv)>1 else 16000000
fd=os.open(str(p)+'.part',os.O_CREAT|os.O_RDWR); os.ftruncate(fd,n)
def f(i):
 e=min(n,i+sz)-1
 for j in range(5):
  try:
   q=u+f'?chunk={i}x{e}' if j else u
   with requests.get(q,headers={'Range':f'bytes={i}-{e}'},stream=True,timeout=(10,22)) as r:
    assert r.status_code==206 and r.headers['Content-Range']==f'bytes {i}-{e}/{n}', (r.status_code,r.headers.get('Content-Range'))
    ix=i
    for c in r.iter_content(1024*512):os.pwrite(fd,c,ix);ix+=len(c)
    assert ix==e+1,ix
    return i
  except Exception as err:
   if j==4: raise RuntimeError((i,repr(err)))
start=time.time()
try:
 with concurrent.futures.ThreadPoolExecutor(28) as ex:
  fs=[ex.submit(f,i) for i in range(0,n,sz)]; bad=0
  for k,h in enumerate(concurrent.futures.as_completed(fs),1):
   try:r=h.result()
   except RuntimeError as e:bad+=1;print(e,flush=True)
   if k%10==0:print('chunks completed',k,'bad',bad,'sec',round(time.time()-start),flush=True)
 if not bad:os.rename(str(p)+'.part',p)
finally:os.close(fd)
