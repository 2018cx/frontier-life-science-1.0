import sys, json
sys.path.insert(0,'/app/analysis')
from net import get
term=' '.join(sys.argv[1:])
r=get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'gds','term':term,'retmode':'json','retmax':200})
ids=r.json()['esearchresult']['idlist']
print('count',r.json()['esearchresult']['count'],'ids',len(ids))
for i in range(0,len(ids),50):
    rr=get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids[i:i+50]),'retmode':'json'})
    d=rr.json()['result']
    for uid in ids[i:i+50]:
        x=d.get(uid,{})
        print(uid, x.get('accession'), x.get('title'), '|', x.get('gdstype'), '| n=',x.get('n_samples'), '|', x.get('taxon'))
