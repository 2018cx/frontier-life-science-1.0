import net,requests,json,time
terms={
'gls_ad':'((GLS[Title/Abstract] OR glutaminase[Title/Abstract]) AND (Alzheimer[Title/Abstract] OR "Alzheimer Disease"[MeSH Terms])) AND gse[Entry Type]',
'criz_gls':'(crizotinib AND (GLS OR glutaminase)) AND gse[Entry Type]',
'criz_rna':'(crizotinib AND (RNA-seq[All Fields] OR transcriptome[All Fields])) AND gse[Entry Type]',
'ad_stage':'(("Alzheimer disease"[MeSH Terms] OR Alzheimer[Title/Abstract]) AND (Braak[All Fields] OR "pathological stage"[All Fields] OR "disease stage"[All Fields])) AND gse[Entry Type]'
}
for key,term in terms.items():
 r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'gds','term':term,'retmax':100,'retmode':'json'},timeout=30).json()
 ids=r['esearchresult']['idlist']; print('\n',key,len(ids),ids)
 if ids:
  time.sleep(.4)
  s=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=30).json()['result']
  for i in ids:
   x=s.get(i,{}); print(i,x.get('accession'),x.get('title'),'n=',x.get('n_samples'),x.get('summary','')[:120].replace('\n',' '))
