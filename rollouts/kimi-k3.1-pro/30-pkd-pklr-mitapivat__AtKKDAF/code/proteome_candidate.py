from pathlib import Path
import requests
root=Path('/app/data/raw/geo')
for gse in ['GSE14588','GSE86912','GSE74053','GSE317453']:
 p=root/f'{gse}_meta.txt'
 print('\n',gse,p.read_text()[:1200] if p.exists() else '')
# Restricted GEO search for exact phrasing in abstract/organism, not general terms.
for q in ['erythrocyte[All Fields] AND "proteomics"[All Fields] AND human[Organism] AND gse[ETYP]','erythrocyte[All Fields] AND "mass spectrometry"[All Fields] AND human[Organism] AND gse[ETYP]']:
 r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'gds','term':q,'retmode':'json','retmax':100},timeout=60)
 ids=r.json()['esearchresult']['idlist'];q2=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=90)
 print('\nQUERY',q)
 if q2.status_code==200:
  j=q2.json()['result']
  for i in ids:print(j[i]['accession'],j[i]['title'],j[i]['suppfile'])
