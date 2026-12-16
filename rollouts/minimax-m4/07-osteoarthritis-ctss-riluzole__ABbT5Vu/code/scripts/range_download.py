import dns_patch,requests,os,sys,concurrent.futures,time
url,out=sys.argv[1],sys.argv[2]; chunk=4*1024*1024
h=requests.head(url,allow_redirects=True,timeout=60); h.raise_for_status(); size=int(h.headers['Content-Length']); print('size',size,url,flush=True)
tmp=out+'.ranges'; os.makedirs(tmp,exist_ok=True)
ranges=[(s,min(s+chunk-1,size-1)) for s in range(0,size,chunk)]
def get(r):
 s,e=r; p=f'{tmp}/{s:012d}_{e:012d}'
 if os.path.exists(p) and os.path.getsize(p)==e-s+1:return p
 for a in range(10):
  try:
   x=requests.get(url,headers={'Range':f'bytes={s}-{e}'},timeout=180)
   if x.status_code!=206 or len(x.content)!=e-s+1:raise RuntimeError((x.status_code,len(x.content)))
   open(p,'wb').write(x.content); return p
  except Exception as ex:
   err=repr(ex); time.sleep(1+a)
 raise RuntimeError(err)
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
 for p in ex.map(get,ranges): print('chunk',os.path.basename(p),flush=True)
with open(out+'.tmp','wb') as w:
 for s,e in ranges:
  with open(f'{tmp}/{s:012d}_{e:012d}','rb') as r:w.write(r.read())
assert os.path.getsize(out+'.tmp')==size
os.replace(out+'.tmp',out); print('written',out,size,flush=True)
