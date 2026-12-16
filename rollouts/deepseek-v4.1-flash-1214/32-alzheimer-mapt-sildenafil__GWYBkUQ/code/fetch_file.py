import sys,os,time,requests,re
sys.path.insert(0,'/app/analysis');import netpatch
u,out=sys.argv[1:3];chunk=int(sys.argv[3]) if len(sys.argv)>3 else 131072
r=requests.get(u,headers={'Range':'bytes=0-0'},timeout=30);cr=r.headers.get('Content-Range','')
total=int(cr.rsplit('/',1)[1]) if '/' in cr else None
print('TOTAL',total,flush=True)
if os.path.exists(out) and (total is None or os.path.getsize(out)==total): print('EXISTS');sys.exit()
open(out,'wb').close()
with open(out,'ab') as f:
 while total is None or f.tell()<total:
  off=f.tell();end=(off+chunk-1) if total else chunk-1
  for a in range(8):
   try:
    rr=requests.get(u,headers={'Range':f'bytes={off}-{end}'},timeout=30);rr.raise_for_status()
    if rr.status_code==200: raise RuntimeError('server ignored range')
    if not rr.content: raise RuntimeError('empty')
    f.write(rr.content);break
   except Exception as e: print('retry',off,a,repr(e),flush=True);time.sleep(2+a*3)
  else:raise RuntimeError('failed')
  if f.tell()%(chunk*5)<chunk: print('progress',f.tell(),total,flush=True)
print('DONE',os.path.getsize(out),flush=True)
