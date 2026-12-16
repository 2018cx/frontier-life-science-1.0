import sys,os,hashlib,json
sys.path.insert(0,'/app/analysis'); import net; net.install(); import requests
os.makedirs('/app/analysis/raw/pdb',exist_ok=True)
for pdb in ['4OGX','4OGY','4PUB','2ANW','5TJX']:
 for suffix in ['cif.gz','xml','pdb']:
  url=f'https://files.rcsb.org/download/{pdb}.{suffix}'
  r=requests.get(url,timeout=120)
  print(pdb,suffix,r.status_code,len(r.content))
  if r.status_code==200: open(f'/app/analysis/raw/pdb/{pdb}.{suffix}','wb').write(r.content)
