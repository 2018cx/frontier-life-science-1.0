import dns_patch,requests,urllib.parse,time
qs=['CTSS knockdown chondrocyte','cathepsin S osteoarthritis cartilage','CTSS overexpression chondrocyte','cathepsin S cartilage','CTSS CRISPR','cathepsin S inhibitor chondrocyte']
for q in qs:
 u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?'+urllib.parse.urlencode({'db':'gds','term':q,'retmode':'json','retmax':100})
 j=requests.get(u,timeout=30).json(); ids=j['esearchresult']['idlist']; print('\n',q,j['esearchresult']['count'],ids)
 if ids:
  s=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=30).json()['result']
  for i in s['uids']: print(i,s[i].get('accession'),s[i].get('title'))
 time.sleep(.4)
