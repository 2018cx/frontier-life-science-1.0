import sys,json
sys.path.insert(0,'/app/analysis');import net;net.install();import requests
for acc in sys.argv[1:]:
 d=requests.get('https://data.rcsb.org/rest/v1/core/entry/'+acc,timeout=60).json()
 print('\n',acc)
 for eid in d['rcsb_entry_container_identifiers']['entity_ids']:
  u='https://data.rcsb.org/rest/v1/core/entity/'+acc+'/'+eid
  x=requests.get(u,timeout=60).json();print('entity',eid,x.get('entity_poly',{}).get('pdbx_description'),x.get('entity_nonpoly',{}).get('comp_id'),x.get('entity_nonpoly',{}).get('name'))
  if x.get('entity_nonpoly'):
   print('  nonpoly',json.dumps(x['entity_nonpoly'],indent=1)[:1500])
  if x.get('entity_poly'):
   print('  poly',x['entity_poly'].get('pdbx_seq_one_letter_code_can','')[:300],x['entity_poly'].get('pdbx_description'))
