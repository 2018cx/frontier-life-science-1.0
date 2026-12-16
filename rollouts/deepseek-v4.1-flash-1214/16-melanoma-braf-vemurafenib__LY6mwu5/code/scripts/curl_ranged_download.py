import sys,os,subprocess,concurrent.futures
url,out,size=sys.argv[1],sys.argv[2],int(sys.argv[3]);chunk=8*1024*1024
jobs=[]
for i,a in enumerate(range(0,size,chunk)):
 b=min(a+chunk-1,size-1);jobs.append((i,a,b,f'{out}.part.{i}'))
def one(j):
 i,a,b,p=j
 cmd=['curl','--fail','--silent','--show-error','--max-time','900','--retry','5','--range',f'{a}-{b}','--resolve','cog.sanger.ac.uk:443:193.62.207.3','-o',p,url]
 subprocess.run(cmd,check=True)
 if os.path.getsize(p)!=b-a+1:raise RuntimeError(f'size {p}')
 return i
with concurrent.futures.ThreadPoolExecutor(max_workers=20) as ex:
 for n,f in enumerate(concurrent.futures.as_completed([ex.submit(one,j) for j in jobs]),1):
  f.result()
  if n%5==0 or n==len(jobs):print('completed',n,'/',len(jobs),flush=True)
with open(out,'wb') as w:
 for i in range(len(jobs)):
  p=f'{out}.part.{i}'
  with open(p,'rb') as r:
   while True:
    z=r.read(4*1024*1024)
    if not z:break
    w.write(z)
  os.unlink(p)
print('final',os.path.getsize(out))
