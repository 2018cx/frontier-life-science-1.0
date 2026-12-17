import time,requests,sys
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
for q in sys.argv[1:]:
 try:
  r=requests.get(base+'esearch.fcgi',params=dict(db='gds',term='('+q+') AND gse[ETYP]',retmode='json',retmax=80),timeout=25).json()['esearchresult'];time.sleep(.45);print(q,r['count'])
  for k in range(0,len(r['idlist']),40):
   d=requests.get(base+'esummary.fcgi',params=dict(db='gds',id=','.join(r['idlist'][k:k+40]),retmode='json'),timeout=35).json()['result'];time.sleep(.45)
   for i in d['uids']:
    a=d[i]; print(a['accession'],a['n_samples'],a['taxon'][:14],a['title'][:110],flush=True)
 except Exception as e:print(e)
