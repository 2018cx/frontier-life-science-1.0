import json, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests
P=Path('analysis/raw'); P.mkdir(exist_ok=True)

def download(name,url,params=None):
 r=requests.get(url,params=params,timeout=45); print(name,r.status_code,len(r.content),flush=True); r.raise_for_status(); (P/name).write_bytes(r.content); return r

genes='KLKB1 SERPING1 F12 PLG KNG1 F11 F10 F2 KLK1'.split()
acc='P03952 P05155 P00748 P00747 P01042 P03951 P00742 P00734 P06870'.split()
urls=[(a+'.json','https://rest.uniprot.org/uniprotkb/'+a+'.json') for a in acc]
urls += [(x+'.cif','https://files.rcsb.org/download/'+x+'.cif') for x in ['2ANY','1ZHM','1XX9','2R2W','1PPB','1SPJ','4ZJ1','6O1G','5TJX','6D4Y','4ZJ3']]
urls += [(x+'.json','https://clinicaltrials.gov/api/v2/studies/'+x) for x in ['NCT02093923','NCT01923226','NCT04030598','NCT04349809','NCT04748856']]

def safe(x):
 try: download(*x)
 except Exception as e: print(e,flush=True)
with ThreadPoolExecutor(8) as e: list(e.map(safe,urls))
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
for gene in genes:
 for cond,term in {'AE':'Angioedema[disease/phenotype]', 'def':'(deficiency[disease/phenotype] OR Hemophilia[disease/phenotype])', 'all':'all[filter]'}.items():
  p=dict(db='clinvar',retmode='json',retmax=1000,term=f'{gene}[gene] AND {term}')
  try:
   download(f'cv_{gene}_{cond}.json',base+'esearch.fcgi',p)
  except Exception as exc: print(exc,flush=True)
  time.sleep(.4)
