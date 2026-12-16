import sys,requests,json
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
for i in ['3MI','T44','OIT']:
 for u in [f'https://data.rcsb.org/rest/v1/core/chemcomp/{i}',f'https://files.rcsb.org/ligands/download/{i}.cif']:
  r=requests.get(u,timeout=60); print(i,u,r.status_code,len(r.content)); open(f'/app/data/raw/{i}_{u.split("/")[-1]}','wb').write(r.content)
  if r.status_code==200:
   try:
    d=r.json(); print(json.dumps(d,indent=1)[:3000])
   except: print(r.text[:500])
