from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import requests,struct,zlib,zipfile,os
D=Path('/app/data/raw/pride_pulldown');D.mkdir(exist_ok=True,parents=True)
base='pride/data/archive/2025/12/PXD028138/proteinGroups_resubmission.txt'; total=3755672
hosts=['http://ftp.pride.ebi.ac.uk/','http://ftp.ebi.ac.uk/']
def req(z):
 start,end=z;p=D/f'{start}-{end}';
 if p.exists() and p.stat().st_size==end-start:return p.read_bytes()
 for it in range(8):
  try:
   r=requests.get(hosts[it%2]+base,params={'part':start} if it>=4 else None,headers={'Range':f'bytes={start}-{end-1}'},timeout=(5,15));assert r.status_code==206 and len(r.content)==end-start and r.headers['Content-Range']==f'bytes {start}-{end-1}/{total}';p.write_bytes(r.content);return r.content
  except Exception as ex: err=str(ex)
 print('FAILED',start,end,err,flush=True);raise IOError((start,end))

step=64<<10
with ThreadPoolExecutor(24) as e:
 out=b''.join(e.map(req,[(i,min(i+step,total)) for i in range(0,total,step)]))
(D/'proteinGroups_resubmission.txt').write_bytes(out)
print('complete',len(out))
