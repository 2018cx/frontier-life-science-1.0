import sys,time,json
sys.path.insert(0,'/app/analysis'); import net; net.install()
import requests
E='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
qs=sys.argv[1:] or ['TDP-43 Alzheimer disease','TDP-43 pathology Alzheimer','TARDBP Alzheimer brain','TDP43 AD brain']
for q in qs:
 r=requests.get(E+'esearch.fcgi',params={'db':'gds','term':q,'retmode':'json','retmax':200},timeout=60).json()['esearchresult']
 ids=r['idlist']; print('\nQUERY',q,'count',r['count'],'ids',len(ids))
 if not ids: continue
 time.sleep(.4)
 s=requests.get(E+'esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=60).json()['result']
 for i in ids:
  x=s.get(i,{})
  print(i,'|',x.get('accession'),'|',x.get('title'),'|',x.get('summary','')[:300].replace('\n',' '))
