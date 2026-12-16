import requests,json
q={'query':{'type':'terminal','service':'text','parameters':{'attribute':'struct.title','operator':'contains_words','value':'dupilumab'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}}
r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q); print(r.status_code,r.text[:5000])
