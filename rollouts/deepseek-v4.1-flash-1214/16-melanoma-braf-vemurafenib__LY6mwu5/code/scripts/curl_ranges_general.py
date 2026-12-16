import sys,os,subprocess,concurrent.futures
url,out,size,host,ip=sys.argv[1],sys.argv[2],int(sys.argv[3]),sys.argv[4],sys.argv[5];chunk=2*1024*1024
jobs=[]
for i,a in enumerate(range(0,size,chunk)):
 b=min(a+chunk-1,size-1);jobs.append((i,a,b,f'{out}.part.{i}'))
def one(j):
 i,a,b,p=j
 cmd=['curl','--fail','--silent','--show-error','--max-time','600','--retry','5','--range',f'{a}-{b}','--resolve',f'{host}:443:{ip}','-o',p,url]
 subprocess.run(cmd,check=True)
 if os.path.getsize(p)!=b-a+1:raise RuntimeError('size')
 return i
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
 for n,f in enumerate(concurrent.futures.as_completed([ex.submit(one,j) for j in jobs]),1):
  f.result()
  if n%3==0 or n==len(jobs):print('completed',n,'/',len(jobs),flush=True)
with open(out,'wb') as w:
 for i in range(len(jobs)):
  p=f'{out}.part.{i}'
  with open(p,'rb') as r:
   for z in iter(lambda:r.read(4*1024*1024),b''):w.write(z)
  os.unlink(p)
print('final',os.path.getsize(out))
