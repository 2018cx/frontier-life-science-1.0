import sys,urllib.request,time
sys.path.insert(0,'/app/analysis'); import netfetch
u='https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv'
step=10_000_000; carry=b''; header=None
for start in range(0,100_000_000,step):
 end=min(start+step-1,95_546_040)
 req=urllib.request.Request(u,headers={'Range':f'bytes={start}-{end}','User-Agent':'evidence-rebuild/1.0'})
 for attempt in range(3):
  try:
   with urllib.request.urlopen(req,timeout=90) as r: b=r.read(); status=r.status
   break
  except Exception as e: print('retry',start,e,flush=True)
 else: raise
 print('chunk',start,len(b),status,flush=True)
 if not b: break
 data=carry+b; lines=data.split(b'\n'); carry=lines[-1]
 if start==0: header=lines[0]
 hits=[x for x in lines[:-1] if x.startswith(b'GLA\t')]
 if hits:
  open('/app/analysis/gnomad_v4.1_GLA_constraint.tsv','wb').write(header+b'\n'+b'\n'.join(hits)+b'\n')
  print('FOUND',len(hits),'AT',start,flush=True); print([x[:200] for x in hits]); break
