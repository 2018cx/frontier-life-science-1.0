from pathlib import Path
import requests,json,time
S=requests.Session();root=Path('/app/data/raw')
for acc in ['P17050','P54803']:
 q={'query':{'type':'terminal','service':'text','parameters':{'attribute':'rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession','operator':'exact_match','value':acc}},'return_type':'polymer_entity','request_options':{'paginate':{'start':0,'rows':500}}}
 r=S.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=60); print(acc,r.status_code,r.text[:200],flush=True)
 if not r.ok: continue
 (root/f'rcsb_{acc}_entity_search.json').write_bytes(r.content)
 ids=[x['identifier'] for x in r.json().get('result_set',[])] if r.ok else []; print(ids,flush=True)
 for ent in ids:
  pdb=ent.split('_')[0]
  for ext,url in [('cif',f'https://files.rcsb.org/download/{pdb}.cif'),('json',f'https://data.rcsb.org/rest/v1/core/entry/{pdb}')]:
   p=root/f'{pdb}.{ext}'
   if not p.exists():
    a=S.get(url,timeout=60);a.raise_for_status();p.write_bytes(a.content)
