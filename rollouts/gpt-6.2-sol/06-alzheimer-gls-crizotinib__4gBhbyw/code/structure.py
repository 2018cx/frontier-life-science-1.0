import json,requests,concurrent.futures,pathlib
out=pathlib.Path('data/raw')
def get(name,url,**kw):
 r=requests.get(url,timeout=30,**kw); print(name,r.status_code,len(r.content),r.text[:250] if not r.ok else '',flush=True); r.raise_for_status(); (out/name).write_bytes(r.content); return r.json()
def term(a,v): return {'type':'terminal','service':'text','parameters':{'attribute':a,'operator':'exact_match','value':v}}
def search(name,node):
 q={'query':node,'return_type':'entry','request_options':{'paginate':{'start':0,'rows':1000},'results_content_type':['experimental']}}
 j=get(name+'.json','https://search.rcsb.org/rcsbsearch/v2/query',params={'json':json.dumps(q)}); l=[x['identifier'] for x in j.get('result_set',[])]; print(name,len(l),l,flush=True); return set(l)
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor() as p:
  a=p.submit(search,'gls_entries',term('rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession','O94925'))
  b=p.submit(search,'vgh_entries',term('rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id','VGH'))
  v=p.submit(get,'vgh.json','https://data.rcsb.org/rest/v1/core/chemcomp/VGH'); d=p.submit(get,'criz_identity.json','https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/crizotinib/property/InChIKey/JSON')
  print('intersection GLS/VGH:',sorted(a.result()&b.result())); print('identity:',v.result().get('rcsb_chem_comp_descriptor'),d.result())
