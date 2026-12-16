import sys,requests,os
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
os.makedirs('/app/data/raw/pdb/assembly',exist_ok=True)
for i in ['3TCT','1F41','4HIS','6E72','6E74','6E77','6E6Z','9S94','9S95','8YQD','6FFT','2ROX']:
 for suffix in ['assembly1.cif.gz','assembly1.pdb.gz','pdb1.gz']:
  u=f'https://files.rcsb.org/download/{i}-{suffix}'
  r=requests.get(u,timeout=120)
  if r.status_code==200:
   open(f'/app/data/raw/pdb/assembly/{i}-{suffix}','wb').write(r.content); print(i,suffix,len(r.content)); break
 else: print('FAIL',i,r.status_code)
