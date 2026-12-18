import requests,time
qs=['ibuprofen differential expression','ibuprofen RNA-seq','ibuprofen treated cells','COX inhibitor transcriptome','indomethacin LPS hypothalamus','aspirin LPS fever','prostaglandin E2 sensory neurons RNA-seq','PGE2 dorsal root ganglion RNA-seq','PTGS2 knockout','COX2 knockout']
for q in qs:
 r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'gds','term':q,'retmode':'json','retmax':50},timeout=60).json()
 ids=r['esearchresult']['idlist']; print('\n##',q,'count',r['esearchresult']['count'])
 if not ids: continue
 time.sleep(.35)
 s=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=60).json()['result']
 for i in ids[:20]:
  x=s[i]
  print(i,x.get('accession'),x.get('entrytype'),x.get('taxon'),x.get('title','')[:160])
 time.sleep(.35)
