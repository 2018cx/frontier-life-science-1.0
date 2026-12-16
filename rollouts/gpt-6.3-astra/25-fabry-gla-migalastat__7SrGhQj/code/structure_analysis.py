import requests
for pid in ['3S5Y','3TV8','1R46']:
 j=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{pid}').json()
 print('\n',pid,j.get('struct',{}).get('title'),j.get('rcsb_entry_info',{}).get('resolution_combined'))
 for e in range(1,5):
  r=requests.get(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{pid}/{e}')
  if r.ok: print(e,r.json().get('rcsb_polymer_entity',{}).get('pdbx_description'))
 b=requests.get(f'https://files.rcsb.org/download/{pid}.cif');open(f'analysis/{pid}.cif','wb').write(b.content)
