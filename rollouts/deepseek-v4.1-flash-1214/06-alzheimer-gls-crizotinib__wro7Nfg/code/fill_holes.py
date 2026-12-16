import requests,net,os,sys,concurrent.futures,time
u,p=sys.argv[1:3]; fd=os.open(p,os.O_RDONLY);size=os.fstat(fd).st_size
pos=0;have=[]
while pos<size:
 try:d=os.lseek(fd,pos,os.SEEK_DATA)
 except OSError:break
 h=os.lseek(fd,d,os.SEEK_HOLE);have.append((d,h));pos=h
os.close(fd);holes=[];pos=0
for a,b in have:
 if pos<a:holes.append((pos,a-1))
 pos=b
if pos<size:holes.append((pos,size-1))
jobs=[]
for a,b in holes:
 for x in range(a,b+1,2*1024*1024):jobs.append((x,min(b,x+2*1024*1024-1)))
def f(ab):
 a,b=ab
 for z in range(10):
  try:
   r=requests.get(u,headers={'Range':f'bytes={a}-{b}'},timeout=(30,180));r.raise_for_status()
   if len(r.content)!=b-a+1:raise IOError((len(r.content),b-a+1))
   with open(p,'r+b') as fo:fo.seek(a);fo.write(r.content)
   return a,b
  except Exception as e:
   if z==9:raise
   time.sleep(min(20,2**z))
t=time.time()
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
 for _ in ex.map(f,jobs):pass
print('filled',sum(b-a+1 for a,b in holes),len(jobs),round(time.time()-t,1))
