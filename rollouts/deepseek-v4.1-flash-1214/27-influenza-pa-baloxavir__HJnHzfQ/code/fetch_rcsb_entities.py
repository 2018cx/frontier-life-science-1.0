#!/usr/bin/env python3
import sys, json, requests
sys.path.insert(0,'/app/analysis'); import netfetch
ids=['6FS6','6FS7','6FS8','6FS9','7K0W','7KAF','7KBC','8T5V','8T5W','6FSB']
out={}
for pid in ids:
    e=netfetch.fetch(f'https://data.rcsb.org/rest/v1/core/entry/{pid}',timeout=30).json()
    ents=[]
    for eid in e.get('rcsb_entry_container_identifiers',{}).get('polymer_entity_ids',[]):
        pe=netfetch.fetch(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{pid}/{eid}',timeout=30).json()
        ents.append(pe)
    out[pid]=ents
    for pe in ents:
        print(pid,pe.get('rcsb_polymer_entity_container_identifiers',{}).get('entity_id'),pe.get('rcsb_polymer_entity',{}).get('pdbx_description'),pe.get('rcsb_polymer_entity_container_identifiers',{}).get('uniprot_ids'),pe.get('entity_poly',{}).get('pdbx_seq_one_letter_code_can','')[:40])
json.dump(out,open('/app/analysis/data/rcsb_polymer_entities.json','w'))
