import sys,json
sys.path.insert(0,'/app/analysis');import net;net.install();import requests
for acc in sys.argv[1:]:
 d=requests.get('https://data.rcsb.org/rest/v1/core/entry/'+acc,timeout=60).json();print('\n',acc)
 for eid in d['rcsb_entry_container_identifiers']['entity_ids']:
  for typ in ['polymer_entity','nonpolymer_entity','water_entity']:
   u=f'https://data.rcsb.org/rest/v1/core/{typ}/{acc}/{eid}';r=requests.get(u,timeout=60)
   if r.status_code==200:
    x=r.json();print('entity',eid,typ);print(json.dumps(x,indent=1)[:3000]);break
