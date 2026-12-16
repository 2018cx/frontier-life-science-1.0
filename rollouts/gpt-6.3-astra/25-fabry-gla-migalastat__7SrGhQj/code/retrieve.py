import requests,json
q={'query':{'type':'terminal','service':'text','parameters':{'attribute':'rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id','operator':'exact_match','value':'DGJ'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}}
r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q);print(r.status_code,r.text[:2000])
