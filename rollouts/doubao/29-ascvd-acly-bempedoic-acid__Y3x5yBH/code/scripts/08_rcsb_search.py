import requests, json
Q={"query":{"type":"group","logical_operator":"and","nodes":[
 {"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession","operator":"exact_match","value":"P53396"}},
 {"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_name","operator":"exact_match","value":"UniProt"}}]},
 "return_type":"entry","request_options":{"paginate":{"start":0,"rows":100},
 "results_content_type":["experimental"],
 "sort":[{"sort_by":"rcsb_entry_info.resolution_combined","direction":"asc"}]}}
r=requests.post("https://search.rcsb.org/rcsbsearch/v2/query",json=Q,timeout=60)
d=r.json()
print("total:",d.get("total_count"))
ids=[e["identifier"] for e in d.get("result_set",[])]
print(ids)
json.dump(ids, open("data/rcsb_acly_entry_ids.json","w"))
