import pathlib, requests, json
out=pathlib.Path('/app/data/structures'); s=requests.Session()
for pdb in ['4OGX','4OGY','4PUB','2ANW','2ANY','6I44','6I58']:
 for e in [1,2,3]:
  r=s.get(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/{e}',timeout=60)
  if r.status_code==200:
   out.joinpath(f'{pdb}_{e}.json').write_bytes(r.content)
   d=r.json()
   print('\n',pdb,e,'chains',d['rcsb_polymer_entity_container_identifiers']['auth_asym_ids'])
   print('uniprot',d['rcsb_polymer_entity_container_identifiers'].get('uniprot_ids'))
   print('descript',d.get('rcsb_polymer_entity',{}).get('pdbx_description'))
   print('sequence',d['entity_poly'].get('pdbx_seq_one_letter_code_can'))
  elif r.status_code!=404:print(pdb,e,r.status_code)
