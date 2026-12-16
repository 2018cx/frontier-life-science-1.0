import sys,requests,json; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
# NCBI E-utilities esearch on ClinVar for ACLY gene and fetch raw variant review status/classification
r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'clinvar','term':'ACLY[gene]','retmax':100,'retmode':'json'},timeout=60)
print(r.status_code,r.text[:1000]); ids=r.json()['esearchresult']['idlist']; print('ClinVar ACLY ids',len(ids))
if ids:
 d=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'clinvar','id':','.join(ids),'retmode':'json'},timeout=120)
 print(d.status_code,len(d.content)); open('/app/data/raw/clinvar_acly_summary.json','wb').write(d.content)
 js=d.json()['result']
 for i in ids[:30]:
  x=js.get(i,{}); print(x.get('title'),x.get('clinical_significance'),x.get('trait_set'),x.get('variation_set'))
