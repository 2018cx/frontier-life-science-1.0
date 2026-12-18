import requests, os, concurrent.futures, math, time
u='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90654001-GCST90655000/GCST90654628/GCST90654628.tsv'
total=250277543; n=12; chunk=math.ceil(total/n); d='/app/analysis/data/hf_chunks'; os.makedirs(d,exist_ok=True)
def get(i):
 a=i*chunk;b=min(total-1,a+chunk-1);p=f'{d}/{i:02d}.part'
 have=os.path.getsize(p) if os.path.exists(p) else 0
 if have==b-a+1:return i,have
 if have> b-a+1: os.remove(p);have=0
 headers={'Range':f'bytes={a+have}-{b}'}
 for attempt in range(5):
  try:
   with requests.get(u,headers=headers,timeout=(10,120),stream=True) as r:
    r.raise_for_status()
    with open(p,'ab') as f:
     for block in r.iter_content(1024*256): f.write(block)
   return i,os.path.getsize(p)
  except Exception as e:
   print('retry',i,e,flush=True);time.sleep(2)
 raise RuntimeError(i)
with concurrent.futures.ThreadPoolExecutor(max_workers=n) as ex:
 for x in concurrent.futures.as_completed([ex.submit(get,i) for i in range(n)]):print('done',x,flush=True)
out='/app/analysis/data/GCST90654628.tsv'
with open(out,'wb') as g:
 for i in range(n):
  with open(f'{d}/{i:02d}.part','rb') as f:
   while b:=f.read(1024*1024):g.write(b)
print('final',os.path.getsize(out),flush=True)
