import sys,requests,json,time
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
terms=['cardiac amyloidosis','amyloid cardiomyopathy','transthyretin heart','TTR cardiomyopathy','amyloidosis myocardium','ATTR-CM','wild-type transthyretin','transthyretin fibril']
for term in terms:
 r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'gds','term':term,'retmax':200,'retmode':'json'},timeout=60)
 d=r.json()['esearchresult']; print('\n',term,'count',d['count'],'ids',d['idlist'][:30]); time.sleep(1)
