import pathlib, requests, json, time
out=pathlib.Path('/app/data'); s=requests.Session()
for gene in ['SERPING1','KLKB1']:
 r=s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'clinvar','term':gene+'[gene]','retmode':'json','retmax':500},timeout=90)
 print(gene,r.status_code,r.text[:800]); out.joinpath('clinvar_'+gene+'_search.json').write_bytes(r.content)
 ids=r.json()['esearchresult']['idlist']
 if ids:
  for i in range(0,len(ids),200):
   batch=ids[i:i+200]
   r=s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'clinvar','id':','.join(batch),'retmode':'json'},timeout=90)
   out.joinpath(f'clinvar_{gene}_summary_{i}.json').write_bytes(r.content)
   print(gene,'summary',i,r.status_code,len(r.content))
   r=s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',params={'db':'clinvar','id':','.join(batch),'retmode':'xml'},timeout=90)
   out.joinpath(f'clinvar_{gene}_raw_{i}.xml').write_bytes(r.content)
   print(gene,'xml',i,r.status_code,len(r.content))
   time.sleep(.4)
