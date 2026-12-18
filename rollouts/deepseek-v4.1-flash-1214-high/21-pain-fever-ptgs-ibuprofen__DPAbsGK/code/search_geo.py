import requests, time, json
queries=[
 '("cyclooxygenase"[Title/Abstract] OR PTGS2[Title/Abstract] OR "prostaglandin-endoperoxide synthase 2"[Title/Abstract]) AND ("fever"[Title/Abstract] OR "hypothalamus"[Title/Abstract]) AND ("knockout"[Title/Abstract] OR "deficient"[Title/Abstract] OR "inhibitor"[Title/Abstract])',
 '(PTGS1[Title/Abstract] OR PTGS2[Title/Abstract] OR cyclooxygenase[Title/Abstract]) AND (nociceptor[Title/Abstract] OR "dorsal root ganglion"[Title/Abstract] OR "DRG"[Title/Abstract]) AND ("expression"[Title/Abstract] OR "pain"[Title/Abstract])',
 '(prostaglandin E2[Title/Abstract] OR PGE2[Title/Abstract]) AND (nociceptor[Title/Abstract] OR "dorsal root ganglion"[Title/Abstract]) AND (sensitization[Title/Abstract] OR sensitisation[Title/Abstract] OR calcium[Title/Abstract])',
 '(ibuprofen[Title/Abstract]) AND (COX1[Title/Abstract] OR COX2[Title/Abstract] OR cyclooxygenase[Title/Abstract]) AND (prostaglandin[Title/Abstract] OR inhibition[Title/Abstract])'
]
for q in queries:
 r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'gds','term':q,'retmode':'json','retmax':20},timeout=60)
 print('\nQUERY',q,'\n',r.status_code,r.text[:400])
 ids=r.json()['esearchresult']['idlist']
 if ids:
  time.sleep(.4)
  s=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=60).json()['result']
  for i in ids:
   x=s.get(i,{})
   print(i,x.get('accession'),x.get('entrytype'),x.get('taxon'),x.get('title','')[:180])
 time.sleep(.5)
