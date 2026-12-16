import json,time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests
P=Path('analysis/raw')
def get(name,url,params=None):
 try:
  r=requests.get(url,params=params,timeout=40); print(name,r.status_code,len(r.content),flush=True); r.raise_for_status(); (P/name).write_bytes(r.content)
 except Exception as e: print(e,flush=True)
for f in sorted(P.glob('cv_*_*.json')):
 if f.stem.endswith('_all'):continue
 gene=f.stem.split('_')[1]
 if gene in {'F2','F10','F11','KLK1'} and f.stem.endswith('_def'):continue
 ids=json.loads(f.read_text())['esearchresult']['idlist'];
 for i in range(0,len(ids),40):
  get(f'vcv_{f.stem[3:]}_{i}.xml','https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',dict(db='clinvar',rettype='vcv',retmode='xml',id=','.join(f'VCV{int(v):09d}' for v in ids[i:i+40]))); time.sleep(.4)
