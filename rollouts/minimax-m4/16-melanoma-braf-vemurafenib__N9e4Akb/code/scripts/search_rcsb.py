import sys,json
sys.path.insert(0,'/app/analysis/scripts')
import dnsutil,requests
queries={
 'text':{'query':{'type':'terminal','service':'full_text','parameters':{'value':'vemurafenib'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}},
 'chemname':{'query':{'type':'terminal','service':'text_chem','parameters':{'attribute':'chem_comp.name','operator':'contains_words','value':'vemurafenib'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}},
}
for name,q in queries.items():
 r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=120)
 print(name,r.status_code,len(r.content),r.text[:500])
 if r.status_code==200:
  open(f'/app/analysis/outputs/rcsb_search_{name}.json','wb').write(r.content)
  x=r.json(); print('total',x.get('total_count')); print([h['identifier'] for h in x.get('result_set',[])])
