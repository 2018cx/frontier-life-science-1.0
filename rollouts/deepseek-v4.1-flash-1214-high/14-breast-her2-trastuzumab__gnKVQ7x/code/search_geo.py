import requests, time, json
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
queries={
 'trast_breast': '(trastuzumab[Title/Abstract] OR Herceptin[Title/Abstract]) AND "breast cancer"[Title/Abstract] AND (RNA-seq[Title/Abstract] OR "expression profiling"[Title/Abstract] OR phosphoproteomics[Title/Abstract])',
 'her2_knock_breast': '(ERBB2[Title/Abstract] OR HER2[Title/Abstract]) AND (knockdown[Title/Abstract] OR knockout[Title/Abstract] OR silencing[Title/Abstract]) AND "breast cancer"[Title/Abstract] AND (RNA-seq[Title/Abstract] OR "expression profiling"[Title/Abstract])',
 'trast_response_cells': 'trastuzumab AND (SKBR3 OR BT474 OR HCC1954) AND (RNA-seq OR expression)',
 'isogenic_her2': '(ERBB2[Title/Abstract] OR HER2[Title/Abstract]) AND (isogenic[Title/Abstract] OR CRISPR[Title/Abstract] OR knockout[Title/Abstract]) AND (trastuzumab[Title/Abstract] OR antibody[Title/Abstract]) AND breast'
}
for name,q in queries.items():
 r=requests.get(base+'esearch.fcgi',params={'db':'gds','term':q,'retmax':30,'retmode':'json','sort':'relevance'},timeout=30)
 ids=r.json()['esearchresult']['idlist']
 print('\n###',name,len(ids))
 if ids:
  time.sleep(.4)
  s=requests.get(base+'esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=30).json()['result']
  for i in ids:
   x=s[str(i)]
   print(i, x.get('accession'), '|',x.get('title'),'|',x.get('gdstype'),'|',x.get('taxon'),'|',x.get('n_samples'))
 time.sleep(.4)
