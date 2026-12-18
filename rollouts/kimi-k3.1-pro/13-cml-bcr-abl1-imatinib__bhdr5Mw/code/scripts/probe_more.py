import requests, json
urls=[
'https://api.figshare.com/v2/account/articles/search',
'https://api.figshare.com/v2/articles/3198757',
'https://api.figshare.com/v2/articles/2798853',
'https://api.figshare.com/v2/articles/24545043',
'https://ndownloader.figshare.com/files/34016804',
'https://ndownloader.figshare.com/files/13515395',
'https://static-content.springer.com/esm/art%3A10.1038%2Fnbt.1990/art%3A10.1038%2Fnbt.1990/MediaObjects/41587_2011_BFnbt1990_MOESM2_ESM.pdf',
'https://static-content.springer.com/esm/art%3A10.1038%2Fnbt.1990/art%3A10.1038%2Fnbt.1990/MediaObjects/41587_2011_BFnbt1990_MOESM3_ESM.pdf',
'https://media.nature.com/original/nature-assets/nbt/journal/v29/n11/extref/nbt.1990-S1.xls',
'https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz',
'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE117nnn/GSE117090/soft/GSE117090_series_matrix.txt.gz',
'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117090&targ=self&form=text&view=quick',
]
s=requests.Session()
# General raw-file repository search, only for direct kinome measurements.
r=s.post('https://api.figshare.com/v2/articles/search',json={'search_for':'Comprehensive analysis of kinase inhibitor selectivity'},timeout=45)
print('FIGSEARCH',r.status_code)
for a in (r.json() if r.ok else []):
 print(json.dumps({k:a.get(k) for k in ['id','title','resource_doi','url']}))
 if a.get('id'):
  rr=s.get(a['url'],timeout=45)
  if rr.ok:
   print('ARTICLEFILES',json.dumps(rr.json().get('files'),indent=2))
s.post('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',data={'db':'gds','term':'K562 imatinib[All Fields] AND gse[Filter]','retmode':'json','retmax':'20'})
r=s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'gds','term':'K562 imatinib[All Fields] AND gse[Filter]','retmode':'json','retmax':'20'},timeout=45)
print('K562 IDs',r.status_code,r.text[:1000])
if r.ok and r.json()['esearchresult']['idlist']:
 rr=s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(r.json()['esearchresult']['idlist']),'retmode':'json'},timeout=45)
 if rr.ok:
  for k,v in rr.json().get('result',{}).items():
   if k!='uids': print(v.get('accession'),v.get('title'),v.get('gdstype'),len(v.get('samples',[])))
for u in urls[5:]:
 try:
  r=s.get(u,timeout=45,stream=True)
  print('PROBE',r.status_code,r.url,r.headers.get('content-type'),r.headers.get('content-length'))
  b=next(r.iter_content(700),b'')
  if 'text' in r.headers.get('content-type',''): print(b.decode('utf8','replace')[:600])
  else:print(repr(b[:50]))
  r.close()
 except Exception as e:print('ERROR',u,type(e).__name__,str(e))
