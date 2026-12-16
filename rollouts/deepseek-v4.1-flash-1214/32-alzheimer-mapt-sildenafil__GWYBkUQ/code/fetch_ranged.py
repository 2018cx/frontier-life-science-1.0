import sys,os,time,requests
sys.path.insert(0,'/app/analysis');import netpatch
u,out=sys.argv[1:3]; chunk=int(sys.argv[3]) if len(sys.argv)>3 else 65536
# len
r=requests.get(u,headers={'Range':'bytes=0-0'},timeout=30); r.raise_for_status(); cr=r.headers.get('Content-Range','');
if '/' not in cr: print(cr);total=len(requests.get(u,timeout=120).content)
else: total=int(cr.rsplit('/',1)[1])
os.makedirs(os.path.dirname(out),exist_ok=True)
if os.path.exists(out) and os.path.getsize(out)==total: print('exists',out,total);sys.exit()
print('TOTAL',total,flush=True)
with open(out,'wb') as f:
 off=0
 while off<total:
  end=min(total-1,off+chunk-1)
  for attempt in range(12):
   try:
    rr=requests.get(u,headers={'Range':f'bytes={off}-{end}'},timeout=20); rr.raise_for_status()
    if len(rr.content)!=end-off+1: raise RuntimeError(f'got {len(rr.content)}')
    f.write(rr.content);off+=len(rr.content);break
   except Exception as e:
    print('retry',off,attempt,repr(e),flush=True);time.sleep(min(20,1+attempt*2))
  else: raise RuntimeError('failed')
  if off%(chunk*10)<chunk: print('progress',off,total,flush=True)
print('DONE',out,os.path.getsize(out),flush=True)
