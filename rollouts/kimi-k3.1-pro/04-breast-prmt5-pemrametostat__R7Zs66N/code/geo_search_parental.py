import requests,time,json
qs=['PRMT5[All Fields] AND MCF7[All Fields] AND parental[All Fields]','PRMT5[All Fields] AND RBKO[All Fields]','PRMT5[All Fields] AND T47D[All Fields] AND siPRMT5[All Fields]']
for q in qs:
 j=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'gds','term':q,'retmax':100,'retmode':'json'},timeout=45).json()['esearchresult'];ids=j['idlist'];print('QUERY',q,'N',j['count'])
 if ids:
  k=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=45).json()['result']
  for i in ids:
   d=k[i];print(json.dumps({a:d.get(a) for a in ['accession','title','summary','entrytype','gse','n_samples']}))
 time.sleep(.5)
