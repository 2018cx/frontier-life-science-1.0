from pathlib import Path
import requests,json
root=Path('/app/data/raw')
s=requests.Session()
# Raw coordinate records (not literature-derived claims)
for pid in ['6NZP']:
 for ext in ['cif','pdb']:
  r=s.get(f'https://files.rcsb.org/download/{pid}.{ext}',timeout=60)
  print(pid,ext,r.status_code,len(r.content))
  if r.ok:(root/'rcsb'/f'{pid}.{ext}').write_bytes(r.content)
# PubChem identity and bioassay inventory
props='CanonicalSMILES,IsomericSMILES,MolecularFormula,MolecularWeight,IUPACName,InChIKey'
r=s.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/deucravacitinib/property/{props}/JSON',timeout=60)
print('pubchem drug',r.status_code)
(root/'pubchem'/'deucravacitinib.json').write_bytes(r.content)
r=s.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/134821691/xrefs/RegistryID/JSON',timeout=60)
print('xrefs',r.status_code,r.text[:500])
for u,n in [
 ('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/134821691/assaysummary/JSON','assaysummary.json'),
 ('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/134821691/assay/AID/JSON','assay_ids.json'),
 ('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/deucravacitinib/SDF?record_type=3d','deucravacitinib.sdf'),
 ('https://www.ebi.ac.uk/pdbe/static/files/pdbechem_v2/components/LB7/LB7.cif','LB7.cif')]:
 try:
  r=s.get(u,timeout=90);print(u,r.status_code,len(r.content)); (root/'pubchem'/n if n.endswith('.json') or n.endswith('.sdf') else root/'rcsb'/n).write_bytes(r.content)
 except Exception as e:print(n,e)
# raw metadata search for name/structure
for term in ['deucravacitinib','BMS-986165','BMS 986165']:
 q={"query":{"type":"terminal","service":"full_text","parameters":{"value":term}},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":100}}}
 r=s.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=60)
 print('search',term,r.status_code,r.text[:1500]); (root/'rcsb'/f'search_{term.replace(" ","_")}.json').write_bytes(r.content)
