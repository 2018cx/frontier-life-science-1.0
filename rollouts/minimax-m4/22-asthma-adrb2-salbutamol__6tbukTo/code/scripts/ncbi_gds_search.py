#!/usr/bin/env python3
import sys,json,time
sys.path.insert(0,'analysis/scripts')
import net,requests
terms=sys.argv[1:]
for term in terms:
 u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi'
 r=requests.get(u,params={'db':'gds','term':term,'retmax':100,'retmode':'json'},timeout=120)
 r.raise_for_status(); ids=r.json()['esearchresult']['idlist']
 print('\nTERM',term,'COUNT',r.json()['esearchresult']['count'],'IDS',','.join(ids))
 if ids:
  s=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=120)
  s.raise_for_status(); d=s.json()['result']
  for i in ids:
   x=d[i]
   print(i,'|',x.get('accession'),'|',x.get('title'),'|',x.get('taxon'),'|',x.get('n_samples'),'|',x.get('gdstype'))
 time.sleep(.4)
