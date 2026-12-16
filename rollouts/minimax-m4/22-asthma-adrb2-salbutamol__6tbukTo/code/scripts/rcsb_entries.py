#!/usr/bin/env python3
import sys,json
sys.path.insert(0,'analysis/scripts')
import net,requests
for pid in sys.argv[1:]:
 r=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{pid}',timeout=120); r.raise_for_status(); d=r.json()
 print('\n',pid)
 print('title',d.get('struct',{}).get('title'))
 print('method',d.get('exptl'))
 print('resolution',d.get('rcsb_entry_info',{}).get('resolution_combined'))
 print('citation',d.get('rcsb_primary_citation',{}).get('title'),d.get('rcsb_primary_citation',{}).get('pdbx_database_id_doi'))
 print('polymer entities',[(e.get('entity_poly',{}).get('pdbx_description'),e.get('rcsb_polymer_entity',{}).get('pdbx_description')) for e in d.get('polymer_entities',[])])
 print('nonpolymer',[(e.get('nonpolymer_comp',{}).get('chem_comp',{}).get('id'),e.get('nonpolymer_comp',{}).get('chem_comp',{}).get('name')) for e in d.get('nonpolymer_entities',[])])
 open(f'analysis/raw/rcsb_{pid}_entry.json','w').write(json.dumps(d,indent=1))
