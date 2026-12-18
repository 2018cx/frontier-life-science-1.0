from pathlib import Path
import requests,json,time
root=Path('/app/data/raw/geo')
# GEO DataSets field-restricted queries; avoid literature conclusions here.
terms=[
('erythrocyte_lcms','(erythrocyte[All Fields] OR "red blood cell"[All Fields]) AND (LC-MS OR mass spectromet* OR proteom*) AND human[Organism] AND gse[ETYP]'),
('erythroblast_lcms','(erythroblast[All Fields] OR erythroid[All Fields]) AND (LC-MS OR mass spectromet* OR proteom*) AND human[Organism] AND gse[ETYP]')]
for name,term in terms:
 r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'gds','term':term,'retmode':'json','retmax':100},timeout=60)
 (root/f'proteomics_{name}_search.json').write_bytes(r.content)
 ids=r.json()['esearchresult']['idlist'];print(name,'total',r.json()['esearchresult']['count'])
 q=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=120)
 if q.status_code==200:
  j=q.json();(root/f'proteomics_{name}_summary.json').write_bytes(q.content)
  for i in ids:
   x=j['result'][i]
   print(x['accession'],x['title'],x['summary'][:250],x['suppfile'])
 time.sleep(1)
# PRIDE archive free-text metadata search for mature RBC raw quantification, no pathway/mechanism aggregation.
for query in ['erythrocyte proteome human','red blood cell proteome human']:
 r=requests.get('https://www.ebi.ac.uk/pride/ws/archive/v3/projects/search',params={'q':query,'pageSize':30,'page':0},timeout=90)
 print('PRIDE',query,r.status_code,len(r.content),r.text[:2000])
 (root/('pride_'+query.split()[0].replace(' ','_')+'.json')).write_bytes(r.content)
 time.sleep(1)
