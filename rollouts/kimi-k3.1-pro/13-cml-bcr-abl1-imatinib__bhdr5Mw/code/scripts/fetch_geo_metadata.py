import requests,json,re,time
s=requests.Session()
terms=['chronic myeloid leukemia[All Fields] AND expression profiling by array[DataSet Type]','GSE117090[All Fields]','GSE5550[All Fields]','GSE144657[All Fields]','K562 imatinib[All Fields]','K562 BCR-ABL1[All Fields]','K562 BCR ABL knockdown[All Fields]','BCR-ABL1 knockdown[All Fields]']
for term in terms:
 try:
  r=s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'gds','term':term+' AND gse[Filter]','retmode':'json','retmax':'25'},timeout=45)
  js=r.json()['esearchresult'];print('QUERY',term,'COUNT',js.get('count'))
  if not js['idlist']:continue
  rr=s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(js['idlist']),'retmode':'json'},timeout=45)
  for k,v in rr.json().get('result',{}).items():
   if k=='uids':continue
   print(v.get('accession'),v.get('gdstype'),'samples',len(v.get('samples',[])),v.get('title'))
   if term in ['GSE117090[All Fields]','GSE5550[All Fields]','GSE144657[All Fields]']:
    open('analysis/data/'+v['accession']+'_esummary.json','w').write(json.dumps(v,indent=2))
 except Exception as e: print(type(e).__name__,str(e))
 time.sleep(.35)
