import sys,json
sys.path.insert(0,'/app/analysis/scripts')
import dnsutil,requests
for attr in ['rcsb_chem_comp_container_identifiers.comp_id','rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id']:
 q={'query':{'type':'terminal','service':'text_chem','parameters':{'attribute':attr,'operator':'exact_match','value':'032'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':1000}}}
 r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=120)
 print(attr,r.status_code,len(r.content),r.text[:300])
 if r.status_code==200:
  x=r.json(); print(x.get('total_count'),[h['identifier'] for h in x.get('result_set',[])])
