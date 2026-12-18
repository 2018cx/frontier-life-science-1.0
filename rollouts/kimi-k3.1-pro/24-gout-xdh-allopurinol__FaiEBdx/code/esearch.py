import urllib.request,urllib.parse,json,xml.etree.ElementTree as ET
queries=['xanthine oxidase','allopurinol','XDH[gene]','gout synovial','gout tophus','hyperuricemia']
for q in queries:
 u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?'+urllib.parse.urlencode({'db':'gds','term':q,'retmax':40,'retmode':'json'})
 d=json.load(urllib.request.urlopen(u))
 json.dump(d,open('/app/data/raw/esearch_gds_'+q.replace(' ','_').replace('[','').replace(']','')+'.json','w'))
 ids=d['esearchresult']['idlist']
 print('\nQUERY',q,'COUNT',d['esearchresult']['count'],'IDS',len(ids))
 if ids:
  u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?'+urllib.parse.urlencode({'db':'gds','id':','.join(ids),'retmode':'json'})
  summary=json.load(urllib.request.urlopen(u))
  json.dump(summary,open('/app/data/raw/esummary_gds_'+q.replace(' ','_').replace('[','').replace(']','')+'.json','w'))
  for x in ids:
   v=summary['result'][x]
   print(v.get('gdsType'),v['accession'],v.get('n_samples'),v['title'],v.get('summary','')[:200])
