import sys,os,requests,concurrent.futures
sys.path.insert(0,os.path.dirname(__file__));import dns_resolve
url,out=sys.argv[1:3]; chunk=int(sys.argv[3]) if len(sys.argv)>3 else 200000; workers=int(sys.argv[4]) if len(sys.argv)>4 else 16
total=int(requests.head(url,timeout=30).headers['Content-Length'])
with open(out,'wb') as f:f.truncate(total)
tasks=[(a,min(total-1,a+chunk-1)) for a in range(0,total,chunk)]
done=0
def one(z):
 global done
 a,b=z
 for k in range(8):
  try:
   r=requests.get(url,headers={'Range':f'bytes={a}-{b}'},timeout=30);r.raise_for_status()
   if len(r.content)!=b-a+1:raise IOError((len(r.content),b-a+1))
   with open(out,'r+b') as f:f.seek(a);f.write(r.content)
   done+=1
   if done%50==0:print(done,'/',len(tasks),flush=True)
   return True
  except Exception:
   if k==7:raise
with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:list(ex.map(one,tasks))
print('complete',total,os.path.getsize(out))
