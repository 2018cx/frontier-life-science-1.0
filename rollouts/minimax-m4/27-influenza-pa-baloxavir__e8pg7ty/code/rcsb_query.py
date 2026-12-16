#!/usr/bin/env python3
import json,sys,requests
from netutil import get
attr=sys.argv[1]; value=sys.argv[2]; out=sys.argv[3]
q={"type":"terminal","service":"text","parameters":{"attribute":attr,"operator":"contains_words","value":value}}
body={"query":q,"return_type":"entry","request_options":{"paginate":{"start":0,"rows":1000},"results_content_type":["experimental"]}}
r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=body,headers={'Content-Type':'application/json'},timeout=60)
r.raise_for_status(); open(out,'w').write(json.dumps(r.json(),indent=2))
print(r.json()['total_count']); print(' '.join(x['identifier'] for x in r.json()['result_set']))
