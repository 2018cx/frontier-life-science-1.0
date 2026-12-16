import gzip,csv,requests,net,concurrent.futures,os,time
urls=[]
with gzip.open('/app/analysis/gse125583_meta.txt.gz','rt') as f:
 for l in f:
  if l.startswith('!Sample_supplementary_file_1'):
   urls=next(csv.reader([l],delimiter='\t'))[1:]
os.makedirs('/app/analysis/gse125583_samples',exist_ok=True)
def one(u):
 u=u.replace('ftp://','https://',1)
 name=u.rsplit('/',1)[-1];p='/app/analysis/gse125583_samples/'+name
 if os.path.exists(p):
  try:
   with gzip.open(p,'rb') as f:
    while f.read(1024*1024):pass
   return name,'cached'
  except: pass
 for z in range(8):
  try:
   r=requests.get(u,timeout=(30,180));r.raise_for_status();open(p,'wb').write(r.content)
   with gzip.open(p,'rb') as f:
    while f.read(1024*1024):pass
   return name,len(r.content)
  except Exception:
   if z==7:raise
   time.sleep(2**min(z,4))
t=time.time();done=0
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
 for x in ex.map(one,urls):
  done+=1
  if done%20==0:print(done,'/',len(urls),round(time.time()-t),flush=True)
print('DONE',len(urls),round(time.time()-t))
