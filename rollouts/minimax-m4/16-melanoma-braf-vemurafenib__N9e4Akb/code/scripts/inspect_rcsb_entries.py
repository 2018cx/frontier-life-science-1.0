import sys,json
sys.path.insert(0,'/app/analysis/scripts')
import dnsutil,requests
ids=['4RZV','5HES','3OG7','5JRQ','5JT2','5JSM']
s=requests.Session()
for i in ids:
 e=s.get(f'https://data.rcsb.org/rest/v1/core/entry/{i}',timeout=120).json()
 title=e.get('struct',{}).get('title')
 res=e.get('rcsb_entry_info',{}).get('resolution_combined')
 method=e.get('exptl',[{}])[0].get('method')
 poly=e.get('rcsb_entry_container_identifiers',{}).get('polymer_entity_ids',[])
 non=e.get('rcsb_entry_container_identifiers',{}).get('nonpolymer_entity_ids',[])
 print('\n',i,title,'|',method,res,'| poly',poly,'non',non)
 for n in non:
  x=s.get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{i}/{n}',timeout=120).json()
  print('  ligand',n,x.get('pdbx_entity_nonpoly',{}).get('comp_id'),x.get('pdbx_entity_nonpoly',{}).get('name'))
 for p in poly:
  x=s.get(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{i}/{p}',timeout=120).json()
  print('  polymer',p,x.get('rcsb_polymer_entity',{}).get('pdbx_description'),x.get('rcsb_polymer_entity',{}).get('pdbx_mutation'))
