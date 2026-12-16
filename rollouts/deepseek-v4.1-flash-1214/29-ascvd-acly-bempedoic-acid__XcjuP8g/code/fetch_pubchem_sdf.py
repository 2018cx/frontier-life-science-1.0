import sys,requests; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
for u,out in [('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/10472693/SDF?record_type=3d','/app/data/raw/bempedoic_acid_3d.sdf'),('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/10472693/SDF?record_type=2d','/app/data/raw/bempedoic_acid_2d.sdf')]:
 r=requests.get(u,timeout=60); print(r.status_code,len(r.content)); open(out,'wb').write(r.content)
