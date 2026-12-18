import pathlib,requests,json,time
out=pathlib.Path('/app/data');s=requests.Session()
for gene in ['SERPING1','KLKB1']:
 ids=[];start=0
 while True:
  r=s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'clinvar','term':gene+'[gene]','retmode':'json','retmax':500,'retstart':start},timeout=90)
  x=r.json()['esearchresult'];ids.extend(x['idlist']);print(gene,start,x['count'],len(x['idlist']),flush=True)
  if len(ids)==int(x['count']):break
  start+=len(x['idlist']);time.sleep(.4)
 out.joinpath('clinvar_'+gene+'_allids.json').write_text(json.dumps(ids))
 for i in range(0,len(ids),200):
  p=out.joinpath(f'clinvar_{gene}_summary_{i}.json')
  if gene=='SERPING1' or not p.exists():
   r=s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'clinvar','id':','.join(ids[i:i+200]),'retmode':'json'},timeout=90)
   p.write_bytes(r.content);print(gene,i,r.status_code,len(r.content),flush=True);time.sleep(.4)
 time.sleep(.4)
