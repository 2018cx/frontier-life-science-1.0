import json,time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests
P=Path('analysis/raw')
def get(name,url,params=None):
 try:
  r=requests.get(url,params=params,timeout=40); print(name,r.status_code,len(r.content),flush=True); r.raise_for_status(); (P/name).write_bytes(r.content)
 except Exception as e: print(e,flush=True)
with ThreadPoolExecutor(8) as ex:
 tasks=[ex.submit(get,f'{x}.cif','https://files.rcsb.org/download/'+x+'.cif') for x in '4OGY 4XDE 6X0S 6D3Y 1KSN 4CRG 8FGX 6I44'.split()]
 tasks += [ex.submit(get,'NM_000892.5.fasta','https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',dict(db='nuccore',id='NM_000892.5',rettype='fasta',retmode='text'))]
 tasks += [ex.submit(get,'4OGX_validation.xml.gz','https://files.rcsb.org/pub/pdb/validation_reports/og/4ogx/4ogx_validation.xml.gz')]
 for t in tasks:t.result()
for f in sorted(P.glob('cv_*_*.json')):
 if f.stem.endswith('_all'):continue
 ids=json.loads(f.read_text())['esearchresult']['idlist'];
 for i in range(0,len(ids),80):
  get(f'{f.stem}_{i}.xml','https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',dict(db='clinvar',rettype='vcv',retmode='xml',id=','.join(ids[i:i+80]))); time.sleep(.4)
