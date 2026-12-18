import json,urllib.request,urllib.parse,time
q='xanthine oxidase'
u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?'+urllib.parse.urlencode({'db':'pcassay','term':q,'retmax':500,'retmode':'json'})
d=json.load(urllib.request.urlopen(u,timeout=60));print(q,'n',d['esearchresult']['count']);json.dump(d,open('/app/data/raw/pcassay_xanthine_esearch.json','w'))
ids=d['esearchresult']['idlist'];print('n returned',len(ids))
for i in range(0,len(ids),100):
 u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?'+urllib.parse.urlencode({'db':'pcassay','id':','.join(ids[i:i+100]),'retmode':'json'})
 try:
  x=json.load(urllib.request.urlopen(u,timeout=60))
  json.dump(x,open(f'/app/data/raw/pcassay_summary_{i}.json','w'))
  for id in ids[i:i+100]:
   r=x['result'][id];print(id,r.get('aid'),r.get('assay_type'),r.get('assay_name'),r.get('description','')[:200])
 except Exception as e:print(type(e).__name__,e)
 time.sleep(.5)
