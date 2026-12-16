import sys,json
sys.path.insert(0,'/app/analysis');import net;net.install();import requests
for acc in sys.argv[1:]:
 u='https://data.rcsb.org/rest/v1/core/entry/'+acc
 r=requests.get(u,timeout=60);print('\n',acc,r.status_code,len(r.content));
 if r.status_code==200:
  d=r.json();print('title',d.get('struct',{}).get('title'));print('method',d.get('exptl'));print('resolution',d.get('rcsb_entry_info',{}).get('resolution_combined'));print('nonpoly',d.get('rcsb_entry_container_identifiers',{}).get('non_polymer_entity_ids'));print('poly',d.get('rcsb_entry_container_identifiers',{}).get('polymer_entity_ids'));print('citation',d.get('rcsb_primary_citation',{}).get('title'))
  open('/app/analysis/rcsb_'+acc+'.json','w').write(json.dumps(d,indent=1))
