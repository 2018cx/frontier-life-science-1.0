import requests,json,pandas as pd
q={'query':{'type':'terminal','service':'text_chem','parameters':{'attribute':'rcsb_chem_comp_container_identifiers.comp_id','operator':'exact_match','value':'VIA'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':50}}}
j=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q).json()
rows=[]
for x in j['result_set']:
 i=x['identifier']; e=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{i}').json(); rows.append({'pdb':i,'title':e['struct']['title']})
pd.DataFrame(rows).to_csv('/app/analysis/out/rcsb_sildenafil_component_entries.csv',index=False)
print('total entries',j['total_count']); print(pd.DataFrame(rows).to_string(index=False))
