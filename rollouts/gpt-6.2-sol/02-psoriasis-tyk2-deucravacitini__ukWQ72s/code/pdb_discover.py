import json,requests,concurrent.futures
S='https://search.rcsb.org/rcsbsearch/v2/query'
D='https://data.rcsb.org/rest/v1/core'
def search(spec):
 label,attr,value=spec
 q={'query': {'type':'terminal','service':'text','parameters':{'attribute':attr,'operator':'exact_match','value':value}},'return_type':'polymer_entity' if label!='LB7' else 'entry','request_options':{'paginate':{'start':0,'rows':500}}}
 r=requests.get(S,params={'json':json.dumps(q)},timeout=20);print(label,r.status_code,flush=True)
 if not r.ok or not r.content: return label,[]
 return label,[i['identifier'] for i in r.json()['result_set']]
def get(pair):
 label,ident=pair
 p=ident.split('_')
 u=D+'/polymer_entity/'+'/'.join(p) if len(p)==2 else D+'/entry/'+ident
 try:
  js=requests.get(u,timeout=10).json()
  if len(p)==2:
   a=js['rcsb_polymer_entity_align']; br=[(r['ref_beg_seq_id'],r['length']) for db in a if db['reference_database_accession']==lookup[label] for r in db['aligned_regions']]
   lig=js['rcsb_polymer_entity_container_identifiers'].get('chem_comp_monomers', [])
   if any(s<=650 and s+n>=600 for s,n in br) or label=='TYK2' and any(s<=1104<=s+n for s,n in br): return ident,br
  else:return ident
 except Exception as e: print(ident,str(e),flush=True)
lookup={'TYK2':'P29597','JAK1':'P23458','JAK2':'O60674','JAK3':'P52333'}
specs=[(a,'rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession',b) for a,b in lookup.items()]+[('LB7','rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id','LB7')]
with concurrent.futures.ThreadPoolExecutor(max_workers=22) as pool:
 for lab,ids in pool.map(search,specs):
  if lab!='LB7':
   open('/app/analysis/pdb_'+lab+'.ids','w').write('\n'.join(ids)+'\n')
  print(lab,len(ids),ids if lab=='LB7' else [x for x in pool.map(get,[(lab,x) for x in ids]) if x],flush=True)
