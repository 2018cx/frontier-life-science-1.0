import pathlib,requests,concurrent.futures,time,hashlib,sys
ROOT=pathlib.Path('/app/data/gwas'); PARTS=ROOT/'parts';PARTS.mkdir(exist_ok=True)
FILES={
'GCST006624_SBP.txt.gz':('https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006624/Evangelou_30224653_SBP.txt.gz',136130586),
'GCST006630_DBP.txt.gz':('https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006630/Evangelou_30224653_DBP.txt.gz',135219424),
}
N_PARTS=16

def fetch_part(args):
 name,url,idx,start,end=args;path=PARTS/f'{name}.part{idx:02d}'
 expected=end-start+1
 if path.exists() and path.stat().st_size==expected:return name,idx,expected,'cached'
 for attempt in range(10):
  try:
   headers={'Range':f'bytes={start}-{end}','User-Agent':'evidence-rebuild/1.0','Accept-Encoding':'identity','Connection':'close'}
   with requests.get(url,headers=headers,stream=True,timeout=(30,180)) as r:
    if r.status_code not in (200,206):r.raise_for_status()
    if r.status_code==200:
     # A server that ignores Range cannot fill a part safely.
     raise RuntimeError('server ignored Range')
    with open(path,'wb') as f:
     for block in r.iter_content(1024*256): f.write(block)
   if path.stat().st_size!=expected:raise RuntimeError(f'short part {path.stat().st_size} != {expected}')
   return name,idx,expected,'ok'
  except Exception as e:
   print(name,idx,'attempt',attempt+1,type(e).__name__,str(e)[:160],flush=True);time.sleep(min(2**attempt,30))
 raise RuntimeError(f'failed part {name} {idx}')

jobs=[]
for name,(url,size) in FILES.items():
 step=(size+N_PARTS-1)//N_PARTS
 for i in range(N_PARTS):
  start=i*step;end=min(size-1,start+step-1)
  if start>=size:continue
  jobs.append((name,url,i,start,end))
with concurrent.futures.ThreadPoolExecutor(max_workers=32) as pool:
 for res in pool.map(fetch_part,jobs):print('PART',*res,flush=True)
for name,(url,size) in FILES.items():
 out=ROOT/name
 with open(out,'wb') as dest:
  for i in range(N_PARTS):
   p=PARTS/f'{name}.part{i:02d}'
   with open(p,'rb') as src:
    while True:
     b=src.read(1024*1024)
     if not b:break
     dest.write(b)
 assert out.stat().st_size==size,(name,out.stat().st_size,size)
 h=hashlib.sha256()
 with open(out,'rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 print('COMPLETE',name,size,h.hexdigest(),flush=True)
