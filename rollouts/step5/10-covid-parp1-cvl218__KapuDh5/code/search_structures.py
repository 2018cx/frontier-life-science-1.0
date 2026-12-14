import json
from pathlib import Path
import requests

results={}
for term in ['CVL218','CVL-218','CVL 218']:
    query={'query':{'type':'terminal','service':'full_text','parameters':{'value':term}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}}
    response=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=query,timeout=60)
    results[term]={'http_status':response.status_code,'total':response.json().get('total_count',0) if response.status_code==200 else 0,'result_ids':[item['identifier'] for item in response.json().get('result_set',[])] if response.status_code==200 else []}
Path('analysis/results/rcsb_cvl218_search.json').write_text(json.dumps(results,indent=2))
print(json.dumps(results,indent=2))
