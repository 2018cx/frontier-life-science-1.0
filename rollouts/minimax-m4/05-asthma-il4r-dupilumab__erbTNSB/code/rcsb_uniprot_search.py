import sys,json
sys.path.insert(0,'/app/analysis')
from net_dns import install
install()
import requests
acc=sys.argv[1]
payload={"query":{"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession","operator":"exact_match","value":acc}},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":1000},"results_content_type":["experimental"]}}
r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=payload,timeout=60)
print('HTTP',r.status_code)
print(r.text)
