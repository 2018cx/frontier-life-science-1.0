import requests,json
q={'query':{'type':'terminal','service':'text','parameters':{'attribute':'rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession','operator':'exact_match','value':'P15056'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':1000}}}
r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q); r.raise_for_status(); ids=[x['identifier'] for x in r.json()['result_set']]
rows=[]
for k in range(0,len(ids),50):
 chunk=ids[k:k+50]
 qs='query { entries(entry_ids: '+json.dumps(chunk)+') { rcsb_id struct { title } nonpolymer_entities { nonpolymer_comp { chem_comp { id name formula } } } } }'
 j=requests.post('https://data.rcsb.org/graphql',json={'query':qs}).json()
 for x in j['data']['entries']:
  comps=sorted({y['nonpolymer_comp']['chem_comp']['id'] for y in (x['nonpolymer_entities'] or []) if y['nonpolymer_comp']['chem_comp']})
  rows.append({'id':x['rcsb_id'],'title':x['struct']['title'],'comps':comps})
hits=[x for x in rows if '032' in x['comps']]
json.dump({'n_braf_entries':len(ids),'vemurafenib_hits':hits},open('/app/analysis/pdb_scan.json','w'),indent=2)
print('entries',len(ids),'032 hits',len(hits))
for x in sorted(hits,key=lambda x:x['id']): print(x['id'],'|',x['title'])
