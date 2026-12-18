from pathlib import Path
import requests,json,hashlib,time
root=Path('/app/data/raw/rcsb');root.mkdir(exist_ok=True,parents=True)
ids=['8XFD','9WDO','9WDQ','9WDT','9VXP','9WEZ','14CK','4IMA','2VGB','2VGF']
payload={"query":{"type":"terminal","service":"text","parameters":{"attribute":"rcsb_chem_comp_descriptor.InChIKey","operator":"exact_match","value":"XAYGBKHKBBXDAK-UHFFFAOYSA-N"}},"return_type":"mol_definition","request_options":{"return_all_hits":True}}
r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=payload,timeout=60)
(root/'search_mitapivat_inchikey.json').write_bytes(r.content)
print('drug structure search',r.status_code,r.text[:1200])
log=[]
for pid in ids:
 urls=[(f'entity_{pid}_1.json',f'https://data.rcsb.org/rest/v1/core/polymer_entity/{pid}/1'),(f'{pid}.cif.gz',f'https://files.rcsb.org/download/{pid}.cif.gz')]
 for name,url in urls:
  r=requests.get(url,timeout=180)
  print(pid,name,r.status_code,len(r.content),flush=True)
  if r.status_code==200:
   (root/name).write_bytes(r.content)
   log.append({'file':name,'url':url,'bytes':len(r.content),'sha256':hashlib.sha256(r.content).hexdigest()})
(root/'fetch_structures_log.json').write_text(json.dumps(log,indent=2))
