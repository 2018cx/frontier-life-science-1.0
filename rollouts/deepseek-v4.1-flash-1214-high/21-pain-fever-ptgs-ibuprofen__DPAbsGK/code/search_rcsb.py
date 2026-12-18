import requests, json
q = {
  "query": {
    "type": "group",
    "logical_operator": "and",
    "nodes": [
      {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession", "operator": "exact_match", "value": "P23219"}},
      {"type": "terminal", "service": "text", "parameters": {"attribute": "chem_comp.id", "operator": "exact_match", "value": "IBU"}}
    ]
  },
  "return_type": "entry",
  "request_options": {"return_all_hits": True, "paginate": {"start": 0, "rows": 100}}
}
r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query', json=q, timeout=60)
print('COX1+IBU', r.status_code, r.text[:2000])
q['query']['nodes'][0]['parameters']['value']='P35354'
r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query', json=q, timeout=60)
print('COX2+IBU', r.status_code, r.text[:2000])
