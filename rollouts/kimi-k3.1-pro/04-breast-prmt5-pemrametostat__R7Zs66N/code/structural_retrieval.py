import requests,json,time
S=requests.Session()
queries={
'pdb_pemrametostat':{'query':{'type':'terminal','service':'text','parameters':{'attr':'rcsb_nonpolymer_entity.name','operator':'exact_match','value':'Pemrametostat'}},'return_type':'entry'},
'pdb_ligand':{'query':{'type':'terminal','service':'text','parameters':{'attr':'rcsb_nonpolymer_entity.name','operator':'contains_words','value':'JMT'}},'return_type':'entry'},
'pdb_target':{'query':{'type':'terminal','service':'full_text','parameters':{'value':'JNJ-64619178'}},'return_type':'entry'},
'pdb_target2':{'query':{'type':'terminal','service':'full_text','parameters':{'value':'pemrametostat'}},'return_type':'entry'},
}
for name,q in queries.items():
 for attempt in range(2):
  try:
   r=S.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=60)
   print(name,r.status_code,len(r.content),r.text[:6000]);break
  except Exception as e: print(name,str(e));time.sleep(1)
for acc in ['O14744','P20070']:
 r=S.get('https://rest.uniprot.org/uniprotkb/'+acc+'.json',timeout=60)
 d=r.json();print('UNIPROT',acc, r.status_code,d['proteinDescription']['recommendedName']['fullName']['value'],d['sequence'])
