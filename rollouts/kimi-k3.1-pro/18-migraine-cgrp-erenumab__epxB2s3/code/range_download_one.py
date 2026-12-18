import requests, concurrent.futures, os, time, json, gzip, hashlib, sys
url='http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90475001-GCST90476000/GCST90475837/harmonised/GCST90475837.h.tsv.gz'
acc='GCST90475837';dest='/app/data/raw/GCST90475837.h.tsv.gz';outdir='/app/data/raw/chunks_'+acc
os.makedirs(outdir,exist_ok=True)
r=requests.head(url,timeout=40);r.raise_for_status();size=int(r.headers['Content-Length']);chunk=4_000_000
print('expected_bytes',size,flush=True)
def fetch(i):
 start=i*chunk;end=min(start+chunk,size)-1
 fn=f'{outdir}/{i:04d}.part';expected=end-start+1
 if os.path.exists(fn) and os.path.getsize(fn)==expected:return i,'cached'
 for attempt in range(7):
  try:
   r=requests.get(url,headers={'Range':f'bytes={start}-{end}'},timeout=150)
   if r.status_code==206 and len(r.content)==expected:
    with open(fn,'wb') as f:f.write(r.content);f.flush();os.fsync(f.fileno())
    print('chunk',i,'ok',flush=True);return i,'downloaded'
   raise RuntimeError((r.status_code,len(r.content),r.text[:60]))
  except Exception as e:
   print('chunk',i,'retry',attempt,repr(e),flush=True);time.sleep(3)
 raise RuntimeError('failed '+str(i))
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
 list(pool.map(fetch,range((size+chunk-1)//chunk)))
with open(dest,'wb') as out:
 for i in range((size+chunk-1)//chunk):
  with open(f'{outdir}/{i:04d}.part','rb') as f:
   while True:
    b=f.read(32_000_000)
    if not b:break
    out.write(b)
 out.flush();os.fsync(out.fileno())
assert os.path.getsize(dest)==size
with gzip.open(dest,'rb') as f:
 while f.read(16_000_000):pass
print(json.dumps({'accession':acc,'bytes':size,'gzip':'valid','md5':hashlib.md5(open(dest,'rb').read()).hexdigest()}),flush=True)
