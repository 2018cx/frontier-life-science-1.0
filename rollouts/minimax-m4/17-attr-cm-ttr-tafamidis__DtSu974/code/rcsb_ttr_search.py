import sys,requests,json
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
queries=[
{"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession","operator":"exact_match","value":"P02766"}},
{"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession","operator":"contains_words","value":"P02766"}},
{"type":"terminal","service":"full_text","parameters":{"value":"transthyretin"}},
]
for q in queries:
 body={"query":q,"return_type":"entry","request_options":{"paginate":{"start":0,"rows":1000},"results_content_type":["experimental"]}}
 r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=body,timeout=120); print('\n',r.status_code,len(r.content),r.text[:300])
 if r.status_code==200:
  d=r.json(); print('total',d.get('total_count')); print([x['identifier'] for x in d.get('result_set',[])][:300])
