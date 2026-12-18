#!/usr/bin/env python3
from pathlib import Path
import json, time, hashlib
import requests
ROOT=Path('/app/data/raw')
QUERIES = [
 ('ensembl','lookup.json','https://rest.ensembl.org/lookup/symbol/homo_sapiens/PKLR?content-type=application/json;expand=1'),
 ('uniprot','P30613.txt','https://rest.uniprot.org/uniprotkb/P30613.txt'),
 ('pubchem','mitapivat_properties.json','https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/mitapivat/property/Title,IUPACName,MolecularFormula,MolecularWeight,CanonicalSMILES,IsomericSMILES,InChIKey/JSON'),
 ('pubchem','mitapivat_sdf.sdf','https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/mitapivat/SDF'),
 ('geo','esearch_erythroid.xml','https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&term=%28erythroid%20OR%20erythropoiesis%29%20AND%20human%5BOrganism%5D&retmax=40&retmode=json'),
 ('geo','esearch_redcell_proteome.xml','https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&term=%28erythrocyte%20OR%20red%20blood%20cell%29%20AND%20human%5BOrganism%5D%20AND%20proteom*&retmax=40&retmode=json'),
]
HEADERS={'User-Agent':'independent-molecular-evidence-analysis/1.0'}
def get(url):
 last=None
 for attempt in range(5):
  try:
   r=requests.get(url,timeout=60,headers=HEADERS)
   if r.status_code==200:return r
   last=RuntimeError(f'HTTP {r.status_code}: {r.text[:300]}')
  except Exception as e:last=e
  time.sleep(2**attempt)
 raise last
log=[]
for section,name,url in QUERIES:
 out=ROOT/section/name
 r=get(url)
 out.write_bytes(r.content)
 rec={'section':section,'file':str(out),'url':url,'status':r.status_code,'bytes':len(r.content),'sha256':hashlib.sha256(r.content).hexdigest()}
 log.append(rec); print(json.dumps(rec))
(ROOT/'fetch_metadata_log.json').write_text(json.dumps(log,indent=2))
