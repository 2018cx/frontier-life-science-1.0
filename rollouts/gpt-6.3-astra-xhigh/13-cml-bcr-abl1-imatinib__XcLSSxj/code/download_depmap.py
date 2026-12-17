import concurrent.futures, urllib.request, pathlib, time, os
url='https://ndownloader.figshare.com/files/46489063'
size=419330454
chunk=8*1024*1024
out=pathlib.Path('/app/analysis/data/CRISPRGeneEffect.csv')
tmp=pathlib.Path('/app/analysis/data/depmap_chunks')
tmp.mkdir(exist_ok=True)
parts=[(i,min(size-1,i+chunk-1)) for i in range(0,size,chunk)]
def get(part):
 a,b=part;p=tmp/f'{a:012d}.part'
 if p.exists() and p.stat().st_size==b-a+1:return a
 for n in range(5):
  try:
   req=urllib.request.Request(url,headers={'Range':f'bytes={a}-{b}','User-Agent':'raw-data-analysis/1.0'})
   with urllib.request.urlopen(req,timeout=120) as r:
    data=r.read()
    if len(data)!=b-a+1:raise RuntimeError(f'{len(data)} != {b-a+1}')
   p.write_bytes(data);return a
  except Exception as e:
   if n==4:raise
   time.sleep(n+1)
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
 for i,a in enumerate(ex.map(get,parts),1):
  print(f'chunk {i}/{len(parts)} complete',flush=True)
with open(out,'wb') as dst:
 for a,b in parts: dst.write((tmp/f'{a:012d}.part').read_bytes())
print('assembled',out.stat().st_size,flush=True)
