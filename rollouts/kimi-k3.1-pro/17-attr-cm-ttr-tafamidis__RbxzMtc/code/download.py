from pathlib import Path
import requests,json
root=Path('/app');(root/'data/structures').mkdir(parents=True,exist_ok=True)
s=requests.Session()
for pdb in ['3TCT','4HIS','8E7D','8G9R','9PX9','1F41','1ICT']:
 path=root/'data/structures'/f'{pdb}.cif'
 if not path.exists():
  for _ in range(4):
   try:
    r=s.get('https://files.rcsb.org/download/'+pdb+'.cif',timeout=40);r.raise_for_status();path.write_bytes(r.content);break
   except requests.RequestException as e:print('retry',pdb,str(e))
for name,url in [
 ('3TCT','https://data.rcsb.org/rest/v1/core/entry/3TCT'),
 ('finngen_phenos','https://r11.finngen.fi/api/phenos')]:
 path=root/'analysis'/('metadata_'+name+'.json')
 if name=='3TCT' and (root/'analysis/pdb.json').exists():
  (root/'analysis/metadata_3TCT.json').write_bytes((root/'analysis/pdb.json').read_bytes())
 elif not path.exists():
  r=s.get(url,timeout=60);r.raise_for_status();path.write_bytes(r.content)
print('done')
