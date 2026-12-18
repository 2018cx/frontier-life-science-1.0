#!/usr/bin/env python3
from pathlib import Path
import requests,hashlib,time,random
root=Path('/app/data/raw/clinvar');root.mkdir(parents=True,exist_ok=True)
url='https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz'
dest=root/'variant_summary.txt.gz'
length=None
for attempt in range(40):
 try:
  offset=dest.stat().st_size if dest.exists() else 0
  headers={'Range':f'bytes={offset}-'} if offset else {}
  with requests.get(url,headers=headers,stream=True,timeout=(30,180)) as r:
   if offset and r.status_code==200:
    print('server ignored range; restart',flush=True);offset=0
   elif offset and r.status_code!=206:raise RuntimeError(f'range response {r.status_code}')
   if length is None:length=int(r.headers.get('content-range','/0').split('/')[-1]) if 'content-range' in r.headers else int(r.headers.get('content-length',0))+offset
   print('attempt',attempt,'offset',offset,'status',r.status_code,'total',length,flush=True)
   last_log=time.time()
   with dest.open('ab' if offset == dest.stat().st_size and offset else 'wb') as f:
    for chunk in r.iter_content(1024*256):
     f.write(chunk)
     if time.time()-last_log>15:
      print('progress',dest.stat().st_size,'of',length,flush=True);last_log=time.time()
  if dest.stat().st_size==length:
   print('COMPLETE',dest.stat().st_size,flush=True)
   h=hashlib.sha256()
   with dest.open('rb') as f:
    for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
   (root/'variant_summary.txt.gz.sha256').write_text(f'{h.hexdigest()}  {dest.name}\n')
   print(h.hexdigest(),flush=True);break
  print('premature EOF',dest.stat().st_size,length,flush=True)
 except Exception as e:print('retry',attempt,repr(e),flush=True)
 time.sleep(min(30,2+attempt))
else:raise RuntimeError('download incomplete')
