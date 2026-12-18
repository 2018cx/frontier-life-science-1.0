import requests,time,json
qs=[
 'fever [Title]',
 'fever hypothalamus RNA-seq',
 'fever brain transcriptome',
 'LPS hypothalamus RNA-seq mouse',
 'lipopolysaccharide hypothalamus single cell',
 'PGE2 hypothalamus',
 'prostaglandin preoptic area',
 'COX2 hypothalamus',
 'PTGS2 hypothalamus',
 'fever knockout mice',
 'fever inflammatory response calcium imaging',
 'PGE2 calcium imaging DRG',
 'DRG RNA-seq inflammatory pain',
 'DRG single cell pain mouse',
 'TRPV1 PGE2',
 'ibuprofen RNA-seq human cells',
 'ibuprofen macrophages RNA-seq',
 'ibuprofen PBMC RNA-seq',
 'ibuprofen COX1 COX2 assay',
 'COX1 COX2 knockdown pain'
]
for q in qs:
 try:
  r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'gds','term':q,'retmode':'json','retmax':30},timeout=30).json()
 except Exception as e: print('ERR',q,e); continue
 ids=r['esearchresult']['idlist']; print('\n##',q,'count',r['esearchresult']['count'])
 if ids:
  time.sleep(.34)
  try:
   s=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=30).json()['result']
   for i in ids[:12]:
    x=s.get(i,{}); print(x.get('accession',i),x.get('entrytype'),x.get('taxon'),x.get('title','')[:170])
  except Exception as e: print('sum ERR',e)
 time.sleep(.34)
