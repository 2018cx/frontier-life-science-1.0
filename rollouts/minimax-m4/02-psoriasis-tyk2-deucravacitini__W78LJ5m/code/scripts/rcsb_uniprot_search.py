import json,sys
sys.path.insert(0,'/app/analysis/scripts')
import netfetch,requests
for acc in sys.argv[1:]:
 attrs=['rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession','rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_name']
 for attr in attrs[:1]:
  q={"query":{"type":"terminal","service":"text","parameters":{"attribute":attr,"operator":"in","value":[acc]}},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":500},"results_content_type":["experimental"]}}
  r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=120)
  print('\n',acc,attr,r.status_code)
  if r.status_code==200:
   d=r.json();print(d.get('total_count'),' '.join(x['identifier'] for x in d.get('result_set',[])))
  else: print(r.text[:1000])
