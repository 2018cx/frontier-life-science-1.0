import sys,json,requests
sys.path.insert(0,'/app/analysis');import net;net.install()
term=sys.argv[1]
r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'gds','term':term,'retmode':'json','retmax':50},timeout=30);ids=r.json()['esearchresult']['idlist'];print('ids',len(ids))
if not ids:raise SystemExit
r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=30);d=r.json()['result']
for i in ids:
 x=d[i];print(i,x.get('accession'),x.get('title'),x.get('n_samples'),x.get('gdsType'),x.get('sampleTaxon'))
