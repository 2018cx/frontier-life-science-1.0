from pathlib import Path
import requests,hashlib,time
items={'depmap_ScreenSequenceMap.csv':46500418,'depmap_AvanaRawReadcounts.csv':46488025}
for n,id in items.items():
 p=Path('/app/data')/n
 for attempt in range(5):
  try:
   with requests.Session() as s:
    a=s.get(f'https://ndownloader.figshare.com/files/{id}',allow_redirects=False,timeout=30)
    a.raise_for_status()
    url=a.headers['Location']
    start=time.time();r=s.get(url,timeout=300)
    print('direct',r.status_code,time.time()-start,len(r.content),flush=True)
    if not r.content:
     import subprocess
     subprocess.run(['curl','-sS','--fail','--max-time','300',url,'-o',str(p)],check=True)
    else:p.write_bytes(r.content)
   print(n,p.stat().st_size,hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
   print(p.open().readline()[:300],flush=True)
   if p.stat().st_size>10000:break
  except Exception as error:print('ERROR',repr(error),flush=True)
 else:raise RuntimeError(n)
