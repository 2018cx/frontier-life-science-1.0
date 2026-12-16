from find import *
u='https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE197289&format=file&file=GSE197289%5FsnRNA-seq%5Fhuman%5Fraw%5Fcounts%2ERDS%2Egz'
n=182486123
def part(i):
 a=i*6000000;b=min(a+6000000,n)-1;f='seg'+str(i)
 if not os.path.exists(f):
  for attempt in range(5):
   r=requests.get(u,headers={'Range':f'bytes={a}-{b}'},timeout=60)
   if r.status_code==206 and len(r.content)==b-a+1:break
  assert r.status_code==206 and len(r.content)==b-a+1;open(f,'wb').write(r.content)
 return f
with c.ThreadPoolExecutor(6) as p:files=list(p.map(part,range(31)))
with open('tg.rds.gz','wb') as out:
 for f in files:out.write(open(f,'rb').read());os.remove(f)
open('sources','a').write('tg.rds.gz '+u+'\n')
