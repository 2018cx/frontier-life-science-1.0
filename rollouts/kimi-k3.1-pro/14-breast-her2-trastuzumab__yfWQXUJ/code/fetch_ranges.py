import requests,time,hashlib,json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
jobs=json.loads(Path('/app/analysis/download_jobs.json').read_text())
base=Path('/app/data/depmap');part=base/'ranges';part.mkdir(exist_ok=True)
for fid,total,checksum,name in jobs:
 fid=int(fid);p=base/name
 infos=[(a,min(a+1048576,total)) for a in range(0,total,1048576)]
 def get(ab):
  a,b=ab;f=part/f'{fid}_{a}_{b}'
  if f.exists() and f.stat().st_size==b-a:return ab,'cache'
  if fid==46489063 and a==0 and p.exists() and p.stat().st_size>=1048576:
   f.write_bytes(p.read_bytes()[:1048576]);return ab,'reused'
  for tr in range(8):
   try:
    r=requests.get(f'https://ndownloader.figshare.com/files/{fid}',headers={'Range':f'bytes={a}-{b-1}'},timeout=(30,180))
    if r.status_code==206 and len(r.content)==b-a:
     f.write_bytes(r.content);return ab,'ok'
    print('bad',fid,a,tr,r.status_code,len(r.content),flush=True)
   except Exception as e:print('retry',fid,a,tr,str(e)[:100],flush=True)
   time.sleep(.2)
  return ab,'FAILED'
 print('BATCH',name,total,flush=True)
 with ThreadPoolExecutor(max_workers=12) as ex:
  for ab,res in ex.map(get,infos):
   if res!='cache':print('range',fid,ab,res,flush=True)
 infos.sort();full=all((part/f'{fid}_{a}_{b}').exists() and (part/f'{fid}_{a}_{b}').stat().st_size==b-a for a,b in infos)
 if full:
  with open(p,'wb') as o:
   for a,b in infos:o.write((part/f'{fid}_{a}_{b}').read_bytes())
  print('COMPLETE',name,total,'md5',hashlib.md5(p.read_bytes()).hexdigest(),'expected',checksum,flush=True)
 else:print('INCOMPLETE',name,sum((part/f'{fid}_{a}_{b}').exists() for a,b in infos),'/',len(infos),flush=True)
