import requests,time
from pathlib import Path
from Bio import SeqIO
from io import StringIO
BASE='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
OUT=Path('/app/data/raw'); OUT.mkdir(parents=True,exist_ok=True)
s=requests.Session(); s.headers['User-Agent']='PA-evidence-analysis/1.0 contact data-analysis'
for virus in ['A','B']:
 term=f'Influenza {virus} virus[Organism] AND polymerase acidic protein[Title]'
 r=s.get(BASE+'esearch.fcgi',params={'db':'protein','term':term,'retmax':10000,'retmode':'json'},timeout=60);r.raise_for_status();d=r.json()['esearchresult']; ids=d['idlist']
 print(virus,'count',d['count'],'ids fetched',len(ids))
 (OUT/f'influenza_{virus}_pa_esearch.json').write_text(r.text)
 dest=OUT/f'influenza_{virus}_pa.fasta'
 total=0
 with dest.open('w') as f:
  for i in range(0,len(ids),200):
   rr=s.get(BASE+'efetch.fcgi',params={'db':'protein','id':','.join(ids[i:i+200]),'rettype':'fasta','retmode':'text'},timeout=120);rr.raise_for_status()
   f.write(rr.text); total+=rr.text.count('>')
   print(virus,i,total)
   time.sleep(.34)
 print('saved',dest,total)
