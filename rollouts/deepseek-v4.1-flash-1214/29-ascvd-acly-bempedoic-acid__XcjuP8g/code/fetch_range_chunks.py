import sys,requests,time,os; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
def fetch(u,p,chunk=262144,n=8):
 if os.path.exists(p) and os.path.getsize(p)>0:
  off=os.path.getsize(p)
 else: off=0
 h=requests.head(u,timeout=60); total=int(h.headers['content-length'])
 while off<total:
  end=min(off+chunk-1,total-1); ok=False
  for i in range(8):
   try:
    r=requests.get(u,headers={'Range':f'bytes={off}-{end}'},timeout=60)
    if r.status_code in (206,200) and len(r.content)==end-off+1:
     with open(p,'ab') as f:f.write(r.content)
     off+=len(r.content); ok=True; print(os.path.basename(p),off,'/',total,flush=True); break
   except Exception as e: pass
   time.sleep(1)
  if not ok: raise RuntimeError('failed chunk')
fetch(sys.argv[1],sys.argv[2],int(sys.argv[3]) if len(sys.argv)>3 else 262144)
