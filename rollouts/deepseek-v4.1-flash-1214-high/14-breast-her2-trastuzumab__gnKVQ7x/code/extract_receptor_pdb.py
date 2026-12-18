import requests,json
# Download minimal CIF/PDB and parse entity/struct_asym/mol sequence mapping to identify trastuzumab chains in newer structures.
for id in ['1N8Z','6OGE','8PWH','9QBF','9QBG','7MN8','6BGT']:
 url=f'https://data.rcsb.org/rest/v1/core/entry/{id}'
 x=requests.get(url,timeout=30).json()
 print('\n',id,x.get('struct',{}).get('title'))
 # entity information via polymer_entity endpoint
 n=x.get('rcsb_entry_container_identifiers',{}).get('polymer_entity_ids',[])
 for eid in n:
  e=requests.get(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{id}/{eid}',timeout=30).json()
  desc=e.get('rcsb_polymer_entity',{}).get('pdbx_description')
  refs=e.get('rcsb_polymer_entity_container_identifiers',{}).get('reference_sequence_identifiers',[])
  asym=e.get('rcsb_polymer_entity_container_identifiers',{}).get('asym_ids',[])
  print(' entity',eid,desc,'refs',[(r.get('database_name'),r.get('database_accession')) for r in refs],'asym',asym)
