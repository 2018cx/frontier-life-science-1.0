from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests,os,time
p=Path('data/raw/ad118.gz.ranges'); sz=p.stat().st_size; bs=2**21
u='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE118nnn/GSE118553/matrix/GSE118553_series_matrix.txt.gz'
fd=os.open(p,os.O_RDWR)
# Existing range writes were atomic per block and the file was preallocated sparse.
q=Path('data/raw/ad118.gz.tmp'); fd2=os.open(q,os.O_RDONLY); s=q.stat().st_size
for a in range(0,s//bs*bs,bs):
 b=os.pread(fd2,bs,a);os.pwrite(fd,b,a)
missing=[a for a in range(0,sz,bs) if not any(os.pread(fd,64,a))]; print('missing',len(missing),'of',len(range(0,sz,bs)),flush=True)
def f(a):
 b=min(sz,a+bs)-1
 for j,t in enumerate(['?download=1','?x=matrix','?range=1','','?tool=geo','?download=yes']):
  try:
   r=requests.get(u+t,headers={'Range':f'bytes={a}-{b}'},timeout=35); assert r.status_code==206 and r.headers['Content-Range']==f'bytes {a}-{b}/{sz}' and len(r.content)==b-a+1,(r.status_code,r.headers.get('Content-Range'),len(r.content)); os.pwrite(fd,r.content,a);return
  except Exception as e:err=e
 print(a,repr(err),flush=True);return a
with ThreadPoolExecutor(16) as p2: bad=[x for x in p2.map(f,missing) if x is not None]
print('bad',bad,flush=True);os.close(fd)
if not bad:p.rename(p.with_suffix(''))
