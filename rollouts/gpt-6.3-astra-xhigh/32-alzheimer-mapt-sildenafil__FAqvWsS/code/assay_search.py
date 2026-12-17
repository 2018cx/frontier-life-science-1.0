# Only experimental screens, no literature extracts, no activity classifications/target lists; keep a file index for raw data discovery.
import gzip,requests,csv
from pathlib import Path
import os,re
os.chdir(Path(__file__).resolve().parent)
url='https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay/Extras/bioassays.tsv.gz'
with requests.get(url,stream=True,timeout=110) as r, open('tables/screen_index.tsv','w') as out:
 r.raise_for_status()
 for line in gzip.open(r.raw,'rt',errors='ignore'):
  a=line.split('\t');
  if len(a)<10 or a[7].lower() not in {'screening','confirmatory'} or re.search('bindingdb|chembl|literature|drugbank|dgidb|pubmed|dsgidb|wikipedia',' '.join([a[4],a[8]]),re.I):continue
  if re.search(r'\btau\b|\bMAPT\b|\bPDE5A?\b|\bcGMP\b|phosphodiesterase 5',a[1],re.I):print(*[a[k] for k in [0,4,7,1]],sep='\t',file=out)
