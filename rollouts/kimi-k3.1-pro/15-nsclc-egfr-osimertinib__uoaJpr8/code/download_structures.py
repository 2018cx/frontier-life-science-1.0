from pathlib import Path
import requests,json
root=Path('/app/analysis/raw')
manifest=[]
for pdb in ['4ZAU','6JWL','6JXT','6LUD','6Z4B']:
 url=f'https://files.rcsb.org/download/{pdb}.cif'; out=root/f'{pdb}.cif'
 r=requests.get(url,timeout=60);r.raise_for_status();out.write_bytes(r.content)
 url=f'https://files.rcsb.org/download/{pdb}-assembly1.cif';r=requests.get(url,timeout=60)
 if r.ok:out=root/f'{pdb}-assembly1.cif';out.write_bytes(r.content)
 manifest.append({'pdb_id':pdb,'url':f'https://files.rcsb.org/download/{pdb}.cif','bytes':(root/f'{pdb}.cif').stat().st_size})
print(json.dumps(manifest,indent=2))
(root/'structures_manifest.json').write_text(json.dumps(manifest,indent=2))
r=requests.get('https://www.ebi.ac.uk/pdbe/static/entry/YY3.cif',timeout=30)
print('component endpoint',r.status_code,r.text[:50])
url='https://files.rcsb.org/pub/pdb/data/monomers/cif/all/yy3.cif'
r=requests.get(url,timeout=30);print('ligand',r.status_code,len(r.content));
if r.ok:(root/'YY3_component.cif').write_bytes(r.content)
url='https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/71496458/JSON'
r=requests.get(url,timeout=30);r.raise_for_status();(root/'PubChem_osimertinib_CID71496458.json').write_bytes(r.content)
print('PubChem JSON',len(r.content))
