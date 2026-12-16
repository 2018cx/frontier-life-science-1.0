import sys;sys.path.insert(0,'/app/analysis');import net
import requests,time
qs={
'geo_asthma_becl':'beclomethasone AND asthma',
'geo_nos2_becl_phrase':'beclomethasone AND NOS2', 
'geo_airway_becl':'beclomethasone AND (airway OR bronchial OR epithelial OR lung OR asthma)',
'geo_human_becl':'beclomethasone AND human',
'geo_fluticasone_epithelial':'fluticasone AND (airway OR bronchial OR epithelial) AND human',
}
for n,q in qs.items():
 r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'gds','term':q,'retmax':100,'retmode':'json'},timeout=60).json()
 ids=r['esearchresult']['idlist']; print('\n###',n,len(ids),ids[:30])
 if ids:
  time.sleep(.4)
  res=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=60).json()['result']
  for i in ids:
   x=res.get(i,{})
   print(i,'|',x.get('accession'),'|',x.get('title'),'| n=',x.get('n_samples'),'|',x.get('gdstype'))
