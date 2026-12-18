from pathlib import Path
import requests,json,time
root=Path('/app/data/raw/geo')
queries=[
('singlecell','("single cell" OR "single-cell") AND erythroid AND human[Organism] AND gse[ETYP]'),
('primarydiff','(proerythroblast OR erythroblast OR "erythroid differentiation") AND "expression profiling by high throughput sequencing"[Filter] AND gse[ETYP]'),
('proteomics','"Proteomic profiling" AND erythrocyte AND human[Organism] AND gse[ETYP]')]
for name,term in queries:
 for attempt in range(3):
  r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'gds','term':term,'retmode':'json','retmax':60},timeout=90)
  try:j=r.json();break
  except:time.sleep(3)
 else:continue
 (root/f'search2_{name}.json').write_bytes(r.content)
 ids=j['esearchresult']['idlist'];print(name,'count',j['esearchresult']['count'])
 for i in range(0,len(ids),20):
  q=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids[i:i+20]),'retmode':'json'},timeout=120)
  try:s=q.json()['result']
  except: print(q.status_code,q.text[:100]);continue
  for x in ids[i:i+20]:
   rec=s[x];print(rec.get('accession'),rec.get('n_samples'),rec.get('title'),rec.get('summary','')[:170])
 time.sleep(1)
