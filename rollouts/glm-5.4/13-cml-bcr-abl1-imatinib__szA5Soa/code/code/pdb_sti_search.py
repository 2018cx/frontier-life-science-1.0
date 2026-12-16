"""RCSB search: all PDB entries containing nonpolymer component STI (imatinib); return entry + polymer UniProt ids."""
import json, requests
q={"query":{"type":"terminal","service":"text_chem","parameters":{"value":"STI","operator":"equals_match"}},
   "return_type":"entry","request_options":{"paginate":{"start":0,"rows":200},"results_content_type":["experimental"],"scopes":["rcsb_chem_comp_descriptor.chem_comp_id"]},
   "node_info":{}}
# simpler: nonpolymer entity search by chem_comp_id
q={"query":{"type":"terminal","service":"text","parameters":{"attribute":"rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id","operator":"exact_match","value":"STI"}},
   "return_type":"entry","request_options":{"paginate":{"start":0,"rows":300},"results_content_type":["experimental"]}}
r=requests.post("https://search.rcsb.org/rcsbsearch/v2/query", json=q).json()
ids=[x['identifier'] for x in r['result_set']]
print('entries with STI:', len(ids))
rows=[]
for i in range(0,len(ids),30):
    chunk=ids[i:i+30]
    # use data API batch graphql
    gql="{ entries(entry_ids: [%s]) { rcsb_id struct { title } rcsb_entry_info { resolution_combined } polymer_entities { rcsb_entity_source_organism { scientific_name } entity_poly { pdbx_seq_one_letter_code_can } rcsb_polymer_entity_container_identifiers { uniprot_ids entry_id auth_asym_ids } } } }" % ",".join('"%s"'%c for c in chunk)
    d=requests.post("https://data.rcsb.org/graphql", json={"query":gql}).json()
    if 'data' not in d: print(d); continue
    for e in [x for x in d['data']['entries'] if x]:
        ups=sorted({u for p in e['polymer_entities'] for u in (p['rcsb_polymer_entity_container_identifiers'].get('uniprot_ids') or [])})
        orgs=sorted({p['rcsb_entity_source_organism'][0]['scientific_name'] for p in e['polymer_entities'] if p['rcsb_entity_source_organism']})
        rows.append({'pdb':e['rcsb_id'],'uniprots':ups,'organisms':orgs,'resolution':e['rcsb_entry_info']['resolution_combined'],'title':e['struct']['title']})
json.dump(rows, open('/app/analysis/tables/pdb_STI_entries.json','w'), indent=1)
for r in rows: print(r['pdb'], r['uniprots'], r['organisms'], r['resolution'], r['title'][:70])
