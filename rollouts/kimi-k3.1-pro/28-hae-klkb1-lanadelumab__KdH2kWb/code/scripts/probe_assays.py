import requests,json,urllib.parse
s=requests.Session()
for q in ['SERPING1[Description] AND plasma kallikrein[All Fields]','SERPING1[Description] AND bradykinin[All Fields]','klklb1[All Fields]','plasma kallikrein[Description] AND factor XI[Description]']:
 r=s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'pcassay','term':q,'retmode':'json','retmax':100},timeout=60)
 print('assay query',q,r.status_code,r.text[:3000])
for q in ['kallikrein','DX-2930','lanadelumab']:
 u='https://www.ebi.ac.uk/proteins/api/proteins?offset=0&size=5&protein='+urllib.parse.quote(q)
 try:
  r=s.get(u,headers={'Accept':'application/json'},timeout=60)
  print('proteins',q,r.status_code,r.text[:1000])
 except Exception as e:print(e)
