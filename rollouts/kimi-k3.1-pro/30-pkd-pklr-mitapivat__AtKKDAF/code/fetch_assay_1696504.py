from pathlib import Path
import requests,json,time
root=Path('/app/data/raw/pubchem')
urls=[
('1696504_description.json','https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/1696504/description/JSON'),
('1696504_data.json','https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/1696504/JSON'),
('1696504_summary.json','https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pcassay&id=1696504&retmode=json'),
('1696504_substances.txt','https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/1696504/sids/TXT'),
]
for name,url in urls:
 r=requests.get(url,timeout=120);print(name,r.status_code,len(r.content),flush=True)
 (root/name).write_bytes(r.content)
 if r.status_code==200 and name.endswith('.json'):
  try:
   j=r.json();print(json.dumps(j,indent=2)[:7000])
  except:pass
