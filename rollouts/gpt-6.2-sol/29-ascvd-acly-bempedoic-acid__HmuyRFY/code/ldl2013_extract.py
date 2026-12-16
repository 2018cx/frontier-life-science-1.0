import requests,gzip,concurrent.futures,os,io
U='https://csg.sph.umich.edu/abecasis/public/lipids2013/jointGwasMc_LDL.txt.gz'; N=58851380; chunk=2_000_000
D='data/raw/glgc2013';os.makedirs(D,exist_ok=True)
def f(a):
 b=min(a+chunk,N)-1;p=f'{D}/{a}'
 if os.path.exists(p) and os.path.getsize(p)==b-a+1:return
 for _ in range(3):
  try:
   with requests.get(U,headers={'Range':f'bytes={a}-{b}'},timeout=25) as r:
    assert r.status_code==206 and len(r.content)==b-a+1;open(p,'wb').write(r.content);return
  except Exception as e: print(a,str(e),flush=True)
 raise RuntimeError(a)
starts=range(0,N,chunk)
with concurrent.futures.ThreadPoolExecutor(20) as e:list(e.map(f,starts))
with open(D+'/full.gz','wb') as out:
 for a in starts:out.write(open(f'{D}/{a}','rb').read())
count=0
with gzip.open(D+'/full.gz','rt') as fd, open('analysis/tables/GLGC2013.tsv','w') as out:
 out.write(next(fd))
 for l in fd:
  x=l.split('\t',2)[1]
  if x.startswith('chr17:') and 39_000_000<=int(x[6:])<=41_100_000:out.write(l);count+=1
print('GLGC2013 sliced',count,flush=True)
