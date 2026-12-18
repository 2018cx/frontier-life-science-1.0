import requests,pathlib
u='https://search.rcsb.org/rcsbsearch/v2/query'
q={'query':{'type':'group','logical_operator':'and','nodes':[{'type':'terminal','service':'text','parameters':{'operator':'exact_match','value':'P03952','attribute':'rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession'}},{'type':'terminal','service':'text','parameters':{'operator':'contains_phrase','value':'chain','attribute':'struct.title'}}]},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}}
r=requests.post(u,json=q,timeout=60)
print('antigen chain title result',r.status_code,[(x['identifier']) for x in r.json().get('result_set',[])])
