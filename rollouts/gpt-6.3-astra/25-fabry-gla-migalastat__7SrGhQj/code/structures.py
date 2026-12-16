import requests
ids=['3S5Y','3THD','3TV8','4CU8','4D1J','4DO5','4FNS','4UFM','6EUH','6TSH','7QQG']
for id in ids:
 j=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{id}').json()
 print(id,j.get('struct',{}).get('title'))
 for ent in [1,2,3]:
  r=requests.get(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{id}/{ent}')
  if r.ok: print(' ',ent,r.json().get('rcsb_polymer_entity',{}).get('pdbx_description'))
