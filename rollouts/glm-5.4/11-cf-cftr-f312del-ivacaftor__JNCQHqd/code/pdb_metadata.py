import requests,json,concurrent.futures,time
ids=['7OTG','6O2P','8EIQ','7OTI','8EIO','6O1V','7SV7','7SVR','7SVD','8EIG','9Y4T','9Y1Q']
base='https://data.rcsb.org/rest/v1/core/'
def get(path):
 r=requests.get(base+path,timeout=40); r.raise_for_status(); return r.json()
out={}
for pdb in ids:
 try:
  e=get('entry/'+pdb)
  ids2=e.get('rcsb_entry_container_identifiers',{})
  d={'entry':e}
  d['nonpolymer']=[get(f'nonpolymer_entity/{pdb}/{i}') for i in ids2.get('non_polymer_entity_ids',[])]
  d['polymer']=[get(f'polymer_entity/{pdb}/{i}') for i in ids2.get('polymer_entity_ids',[])]
  out[pdb]=d
  chem=[]
  for x in d['nonpolymer']:
   a=x.get('pdbx_entity_nonpoly',{}); chem.append((x.get('rcsb_id'),a.get('comp_id'),a.get('name'),x.get('rcsb_nonpolymer_entity',{}).get('pdbx_description')))
  pol=[]
  for x in d['polymer']:
   p=x.get('entity_poly',{}); pol.append((x.get('rcsb_id'),p.get('pdbx_seq_one_letter_code_can','')[:20],len(p.get('pdbx_seq_one_letter_code_can','')),p.get('pdbx_strand_id'),x.get('rcsb_polymer_entity',{}).get('pdbx_description')))
  print(pdb,'release',e.get('rcsb_accession_info',{}).get('initial_release_date'),'method',e.get('exptl',[{}])[0].get('method'))
  print(' chem',chem)
  print(' polymer',pol)
 except Exception as ex: print(pdb,type(ex).__name__,str(ex)[:300])
open('/app/data/pdb_metadata.json','w').write(json.dumps(out,indent=2))
