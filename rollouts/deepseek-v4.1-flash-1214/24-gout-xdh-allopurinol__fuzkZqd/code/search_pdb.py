import sys,json;sys.path.insert(0,'/app/analysis');import net_tools,requests;net_tools.arm()
for q in ['allopurinol xanthine oxidase','oxypurinol xanthine oxidase','human xanthine oxidoreductase']:
 payload={'query':{'type':'terminal','service':'full_text','parameters':{'value':q}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':50}}}
 r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=payload,timeout=60);print(q,r.status_code,r.text[:500])
