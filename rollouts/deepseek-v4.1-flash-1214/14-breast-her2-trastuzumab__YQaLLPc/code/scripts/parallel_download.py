import sys,requests,os,concurrent.futures
sys.path.insert(0,'/app/analysis/scripts');import net
url,out=sys.argv[1:3];chunk=int(sys.argv[3]) if len(sys.argv)>3 else 524288;workers=int(sys.argv[4]) if len(sys.argv)>4 else 8
h=requests.head(url,timeout=30);size=int(h.headers.get('content-length','0'));print('size',size,flush=True)
if h.headers.get('accept-ranges')!='bytes' or not size:raise SystemExit('no ranges')
ranges=[(a,min(a+chunk-1,size-1)) for a in range(0,size,chunk)]
def get(rg):
 a,b=rg
 for i in range(5):
  try:
   x=requests.get(url,headers={'Range':f'bytes={a}-{b}'},timeout=120);x.raise_for_status()
   if len(x.content)!=b-a+1:raise IOError((len(x.content),a,b))
   return a,x.content
  except Exception:
   if i==4:raise
   import time; time.sleep(5*(i+1))
with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex: parts=list(ex.map(get,ranges))
parts.sort();tmp=out+'.part'
with open(tmp,'wb') as f:
 for a,d in parts:f.write(d)
os.replace(tmp,out);print('done',os.path.getsize(out),flush=True)
