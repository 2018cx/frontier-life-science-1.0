import requests, json, concurrent.futures
r='https://search.rcsb.org/rcsbsearch/v2/query'
def search(a,o,v,ret='entry'):
 q={'query':{'type':'terminal','service':'text','parameters':{'attribute':a,'operator':o,'value':v}},'return_type':ret,'request_options':{'paginate':{'start':0,'rows':100}}}
 z=requests.get(r,params={'json':json.dumps(q)},timeout=20);print(a,z.status_code,z.text[:300] if not z.ok else (z.json().get('total_count'),[x['identifier'] for x in z.json().get('result_set',[])]))
def zen():
 z=requests.get('https://zenodo.org/api/records',params={'q':'mavacamten','size':30},timeout=20).json(); print('zenodo data titles/files:',[(x['id'],x['metadata']['title'],[(f['key'],f['size']) for f in x.get('files',[])]) for x in z['hits']['hits'] if x.get('files')]);
def bs():
 z=requests.get('https://www.ebi.ac.uk/biostudies/api/v1/search',params={'query':'mavacamten'},timeout=20).json();print('biostudies data titles:',[(x.get('accession'),x.get('title','')[:180]) for x in z.get('hits',[])])
with concurrent.futures.ThreadPoolExecutor() as e:
 fs=[e.submit(search,'rcsb_chem_comp_descriptor.InChIKey','exact_match','RLCLASQCAPXVLM-NSHDSACASA-N','mol_definition'),e.submit(search,'struct.title','contains_words','mavacamten'),e.submit(search,'chem_comp.name','exact_match','mavacamten','mol_definition'), e.submit(zen),e.submit(bs)]
 for f in fs:
  try:f.result()
  except Exception as er:print(repr(er))
