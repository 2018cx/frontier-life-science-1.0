import sys,time
sys.path.insert(0,'/app/analysis/scripts')
import dnsutil,requests
queries=[
 'vemurafenib melanoma patient biopsy',
 'PLX4032 melanoma patient biopsy',
 'vemurafenib melanoma on treatment',
 'vemurafenib melanoma early response',
 'vemurafenib melanoma pre post biopsy',
 'PLX4032 melanoma tumor RNA-seq',
 'vemurafenib clinical melanoma transcriptome'
]
s=requests.Session()
for q in queries:
 r=s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'gds','term':q,'retmode':'json','retmax':200},timeout=60)
 ids=r.json()['esearchresult']['idlist']; print('\nQUERY',q,'N',len(ids))
 if ids:
  time.sleep(.4)
  x=s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=60).json()['result']
  for i in ids:
   y=x.get(i,{})
   if y.get('entrytype')=='GSE' or str(y.get('accession','')).startswith('GSE'):
    print(y.get('accession'),y.get('n_samples'),y.get('title'))
 time.sleep(.4)
