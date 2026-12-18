import requests,time
qs=['cyclooxygenase fever knockout','PTGS2 fever','COX2 fever lipopolysaccharide','prostaglandin fever hypothalamus','DRG PTGS2 pain','dorsal root ganglion prostaglandin nociceptor','ibuprofen cyclooxygenase']
for q in qs:
 r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'gds','term':q,'retmode':'json','retmax':30},timeout=60).json()
 ids=r['esearchresult']['idlist']; print('\n',q,'count',r['esearchresult']['count'])
 if ids:
  time.sleep(.35)
  s=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=60).json()['result']
  for i in ids[:15]:
   x=s[i]; print(i,x.get('accession'),x.get('entrytype'),x.get('taxon'),x.get('title','')[:150])
 time.sleep(.35)
