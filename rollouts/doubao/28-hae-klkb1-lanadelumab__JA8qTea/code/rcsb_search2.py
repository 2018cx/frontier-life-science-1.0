import requests, json
url="https://search.rcsb.org/rcsbsearch/v2/query"
queries = {
 "uniprot_P03952": {"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession","operator":"exact_match","value":"P03952"}},
 "entity_name_contains_lanadelumab": {"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity.pdbx_description","operator":"contains_phrase","value":"lanadelumab"}},
 "struct_title": {"type":"terminal","service":"text","parameters":{"attribute":"struct.title","operator":"contains_phrase","value":"lanadelumab"}},
}
for name,q in queries.items():
    payload={"query":q,"return_type":"entry","request_options":{"return_all_hits":True}}
    r=requests.post(url,json=payload,timeout=60)
    print("###",name,r.status_code)
    if r.status_code==204:
        print("no hits"); continue
    d=r.json()
    print("total:",d.get("total_count"))
    print([h["identifier"] for h in d.get("result_set",[])])
