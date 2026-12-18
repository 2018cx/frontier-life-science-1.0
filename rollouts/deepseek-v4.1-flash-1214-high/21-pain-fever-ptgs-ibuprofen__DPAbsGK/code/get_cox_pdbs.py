import requests, json
for name,acc in [('PTGS1','P23219'),('PTGS2','P35354')]:
 q={"query":{"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession","operator":"exact_match","value":acc}},"return_type":"entry","request_options":{"return_all_hits":True}}
 r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=60)
 print(name,r.status_code,len(r.json().get('result_set',[])))
 json.dump(r.json(),open(f'/app/analysis/{name}_pdbs.json','w'),indent=2)
