"""Search metadata only for appropriate public vascular perturbation; no MoA lookups."""
import urllib.request,urllib.parse,json,re,time
queries=['Cacna1c AND aorta','CACNA1C AND knockdown','Cacna1c AND "vascular"','CACNA1C AND "smooth muscle"','nifedipine AND "aorta"','Cacna1c AND "mesenteric"','CACNA1C AND "endothelial"']
for q in queries:
 url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&retmax=20&retmode=json&term='+urllib.parse.quote(q)
 j=json.loads(urllib.request.urlopen(url,timeout=40).read())['esearchresult']
 print('QUERY',q,j['count'],j['idlist'])
 for uid in j['idlist']:
  u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&retmode=json&id='+uid
  x=json.loads(urllib.request.urlopen(u,timeout=40).read())['result'][uid]
  if x.get('accession','').startswith('GSE'):
   print(x['accession'],x['title'],x['suppfile'],x.get('summary','')[:350])
