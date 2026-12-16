#!/usr/bin/env python3
import requests,json
queries={
 'component_A1D8H':{"query":{"type":"terminal","service":"text_chem","parameters":{"attribute":"rcsb_chem_comp_container_identifiers.comp_id","operator":"exact_match","value":"A1D8H"}},"return_type":"entry","request_options":{"return_all_hits":True}},
 'uniprot_Q9UKE5':{"query":{"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession","operator":"exact_match","value":"Q9UKE5"}},"return_type":"entry","request_options":{"return_all_hits":True}}
}
out={}
for k,q in queries.items():
 r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=60); print(k,r.status_code,len(r.content)); print(r.text[:3000]); out[k]=r.json() if r.status_code==200 else r.text
json.dump(out,open('/app/analysis/logs/rcsb_ligand_and_uniprot_search.json','w'),indent=1)
