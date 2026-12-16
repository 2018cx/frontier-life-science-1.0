import json,requests
from pathlib import Path
params=[('rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id','C5U'),('rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession','Q13936')]
sets=[]
for attribute,value in params:
 q={'query':{'type':'terminal','service':'text','parameters':{'attribute':attribute,'operator':'exact_match','value':value}},'return_type':'entry','request_options':{'return_all_hits':True}}
 r=requests.get('https://search.rcsb.org/rcsbsearch/v2/query',params={'json':json.dumps(q)},timeout=15);r.raise_for_status();j=r.json();Path(f'data/raw/rcsb_{value}.json').write_text(json.dumps(j)); hits={x['identifier'] for x in j['result_set']};sets.append(hits);print(value,len(hits),sorted(hits))
print('intersection',sets[0]&sets[1]);
