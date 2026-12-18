import requests, json
queries=[
('gds','chronic phase CML[All Fields] AND gse[Filter]','50'),
('gds','(K562[All Fields] OR KU812[All Fields]) AND gse[Filter]','30'),
('gds','chronic myeloid leukaemia BCR-ABL1[All Fields] AND gse[Filter]','20'),
]
with requests.Session() as s:
 for db,term,n in queries:
  p={'db':db,'term':term,'retmode':'json','retmax':n,'tool':'raw_evidence_analysis','email':'redacted-contact'}
  try:
   r=s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params=p,timeout=40)
   print('NCBI',r.status_code,r.url);print(r.text[:1500])
   if r.status_code==200:
    ids=r.json()['esearchresult']['idlist']
    r2=s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':db,'id':','.join(ids),'retmode':'json'},timeout=40)
    print('SUMMARY',r2.status_code,r2.text[:18000])
  except Exception as e:print(type(e).__name__,e)
 for url in [
  'https://depmap.org/portal/api/downloads',
  'https://depmap.org/portal/api/downloads?release=DepMap%20Public%2024Q2',
  'https://api.figshare.com/v2/articles/24622095',
  'https://api.figshare.com/v2/articles/25023686',
  'https://www.depmap.org/portal/download/api/downloads',
  'https://downloads.molbiol.ox.ac.uk/icl/Davis_SI.pdf',
  'https://media.nature.com/original/nature-assets/nbt/journal/v29/n11/extref/nbt.1990-S1.pdf',
  'https://media.nature.com/original/nature-assets/nbt/journal/v29/n11/extref/nbt.1990-S2.pdf',
 ]:
  try:
   r=s.get(url,timeout=40,stream=True)
   print('PROBE',url,r.status_code,r.headers.get('content-type'),r.headers.get('content-length'))
   if r.headers.get('content-type','').startswith(('application/json','text')):
    print(r.text[:600])
   r.close()
  except Exception as e: print('PROBE',url,type(e).__name__,str(e))
