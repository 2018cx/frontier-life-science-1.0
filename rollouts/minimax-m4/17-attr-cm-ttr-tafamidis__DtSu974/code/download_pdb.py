import sys, os, requests
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
os.makedirs('/app/data/raw/pdb',exist_ok=True)
ids=['3TCT','4HIS','6E72','6E74','6E77','6E6Z','9S94','9S95','8YQD','6FFT','8AWW','1F41','2ROX','1F1E','1F1F','1F1G','1F1H','1F1I','1F1J','1F1K','1F1L','1F1M','1F1N','1F1O','1F1P','1F1Q','1F1R','1F1S','1F1T','1F1U','1F1V','1F1W','1F1X','1F1Y','1F1Z']
for i in ids:
 for ext in ['cif','pdb']:
  u=f'https://files.rcsb.org/download/{i}.{ext}'
  r=requests.get(u,timeout=60)
  if r.status_code==200:
   open(f'/app/data/raw/pdb/{i}.{ext}','wb').write(r.content); print(i,ext,len(r.content)); break
 else: print('FAIL',i,r.status_code)
