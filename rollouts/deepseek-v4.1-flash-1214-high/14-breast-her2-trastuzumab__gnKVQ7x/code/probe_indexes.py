import requests,json,re
queries=[
 ('GEO_her2_knockdown_breast','ERBB2[Title/Abstract] AND (knockdown OR knockout OR silencing OR ablation OR depletion) AND "breast cancer"[Title/Abstract] AND (RNA-seq OR "RNA sequencing" OR "expression profiling")'),
 ('GEO_trastuzumab_screen','trastuzumab AND (RNA-seq OR "expression profiling") AND (cell OR xenograft OR mouse)'),
 ('GEO_df').join(['',''])]
for name,q in queries:
 r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'gds','term':q,'retmax':100,'retmode':'json'},timeout=30)
 ids=r.json()['esearchresult']['idlist']; print('\n###',name,len(ids))
 if ids:
  s=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=30).json()['result']
  for i in ids:
   x=s[str(i)]; t=x.get('title','')
   if x.get('gdstype','').startswith('Expression') or 'Expression' in x.get('gdstype',''):
    print(i,x.get('accession'),'|',t[:160],'|',x.get('n_samples'))
