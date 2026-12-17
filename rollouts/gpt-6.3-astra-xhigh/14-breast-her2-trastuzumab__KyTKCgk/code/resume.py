from parts import *
import sys

def finish(n):
 x=files[n];o=Path('raw',n+'.chunks');f=Path('raw',n);jobs=[]
 if f.exists():return
 o.touch()
 with o.open('rb') as h:
  for j in range((x['size']+chunk-1)//chunk):
   h.seek(j*chunk);b=h.read(chunk)
   if len(b)<min(chunk,x['size']-j*chunk) or b'\0' in b:jobs.append(j)
 print(n,len(jobs),'parts',flush=True)
 with ThreadPoolExecutor(14) as ex:
  for k,j in enumerate(ex.map(lambda j:part(x,j),jobs)):
   if (k+1)%10==0:print(k+1,flush=True)
 assert hashlib.file_digest(o.open('rb'),'md5').hexdigest()==x['computed_md5'],n
 o.rename(f);print('verified',n,flush=True)
 with open('sources.tsv','a') as a:print(n,x['download_url'],hashlib.file_digest(f.open('rb'),'sha256').hexdigest(),sep='\t',file=a)
if __name__=='__main__':finish(sys.argv[1])
