import requests, os
ids=['6Y3C','5F19','5F1A','5IKQ','5IKR','5IKT','5IKV','5KIR','3N8Z','1PQ5']
os.makedirs('/app/analysis/pdb',exist_ok=True)
s=requests.Session()
for pdb in ids:
 u=f'https://files.rcsb.org/download/{pdb}.cif'
 r=s.get(u,timeout=120)
 print(pdb,r.status_code,len(r.content))
 if r.ok:
  open(f'/app/analysis/pdb/{pdb}.cif','wb').write(r.content)
