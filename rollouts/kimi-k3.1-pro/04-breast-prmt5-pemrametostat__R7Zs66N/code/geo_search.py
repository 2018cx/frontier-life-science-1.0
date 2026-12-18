import requests,xml.etree.ElementTree as E,json,pathlib,time
S=requests.Session()
terms=['MCF7[All Fields] AND RB1[All Fields]','RB1[All Fields] AND PRMT5[All Fields]','GSK3326595[All Fields]','pemrametostat[All Fields]','PRMT5[All Fields] AND breast[All Fields] AND knockout[All Fields]']
for term in terms:
 try:
  j=S.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'gds','term':term,'retmax':'100','retmode':'json'},timeout=60).json()
  ids=j['esearchresult']['idlist'];print('QUERY',term,'N',j['esearchresult']['count'],'IDS',ids)
  if ids:
   x=S.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=60).json()
   for i in ids:
    d=x['result'][i];print(i,{k:d.get(k) for k in ['accession','gds','title','summary','entrytype','taxon','gse','ftplink','n_samples']})
 except Exception as e:print(type(e).__name__,e)
 time.sleep(.4)
