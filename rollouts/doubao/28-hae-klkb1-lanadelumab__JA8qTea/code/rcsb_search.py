import requests, json
queries = {
 "lanadelumab_text": {"type":"terminal","service":"full_text","parameters":{"value":"lanadelumab"}},
 "klkb1_uniprot": {"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession","operator":"exact_match","value":"P03952"}},
}
for name,q in queries.items():
    payload={"query":q,"return_type":"entry","request_options":{"return_all_hits":True}}
    r=requests.post("https://search.rcsb.org/rcsbsearch/v2/query",json=payload,timeout=60)
    print("###",name,r.status_code)
    if r.ok:
        d=r.json()
        print("total:",d.get("total_count"))
        for h in d.get("result_set",[]):
            print(h["identifier"])
    else:
        print(r.text[:500])
