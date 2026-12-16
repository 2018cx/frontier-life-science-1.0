import dns_patch,requests,urllib.parse,time
for q in ['riluzole','riluzole[Title]','riluzole[All Fields]']:
 u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?'+urllib.parse.urlencode({'db':'gsm','term':q,'retmode':'json','retmax':500})
 j=requests.get(u,timeout=30).json(); ids=j['esearchresult']['idlist']; print('\n',q,j['esearchresult']['count'],len(ids),ids[:20])
 if ids:
  for i in range(0,len(ids),100):
   s=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gsm','id':','.join(ids[i:i+100]),'retmode':'json'},timeout=30).json()['result']
   for k in s['uids']: print(k,s[k].get('accession'),s[k].get('title'),s[k].get('gse'))
 time.sleep(.4)
