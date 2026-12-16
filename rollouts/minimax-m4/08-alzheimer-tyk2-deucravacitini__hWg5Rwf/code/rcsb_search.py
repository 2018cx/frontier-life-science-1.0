import sys,json,time
sys.path.insert(0,'/app/analysis');import net;net.install();import requests
queries=[
 {'query':{'type':'terminal','service':'full_text','parameters':{'value':'deucravacitinib'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}},
 {'query':{'type':'terminal','service':'full_text','parameters':{'value':'BMS-986165'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}},
 {'query':{'type':'terminal','service':'text','parameters':{'attribute':'rcsb_entry_info.struct.title','operator':'contains_words','value':'TYK2'}},'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100}}},
]
for q in queries:
 r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=60);print(r.status_code,len(r.content),r.text[:300]);
 if r.status_code==200:
  d=r.json();print('total',d.get('total_count'));print([x['identifier'] for x in d.get('result_set',[])][:100])
