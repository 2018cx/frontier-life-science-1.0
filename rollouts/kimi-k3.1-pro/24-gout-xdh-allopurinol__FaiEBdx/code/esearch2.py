import urllib.request,urllib.parse,json,time
qs=['xanthine AND allopurinol','allopurinol AND hyperuricemia','XDH AND allopurinol','hyperuricemia[Source Name]','gout tophus']
for q in qs:
 u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?'+urllib.parse.urlencode({'db':'gds','term':q,'retmax':80,'retmode':'json'})
 try:
  d=json.load(urllib.request.urlopen(u,timeout=60))
  time.sleep(.5)
  ids=d['esearchresult']['idlist']
  print('\nQUERY',q,'COUNT',d['esearchresult']['count'])
  if not ids:continue
  u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?'+urllib.parse.urlencode({'db':'gds','id':','.join(ids),'retmode':'json'})
  s=json.load(urllib.request.urlopen(u,timeout=60));time.sleep(.5)
  json.dump(s,open('/app/data/raw/gds_esummary_'+q.replace(' ','_').replace('[','').replace(']','').replace('/','_')+'.json','w'))
  for x in ids:
   r=s['result'][x]
   if r['accession'].startswith('GSE'):
    print('\n',r['accession'],r['n_samples'],r['title'],'\n',r['summary'][:900])
 except Exception as e: print(q,type(e).__name__,e)
 time.sleep(.6)
