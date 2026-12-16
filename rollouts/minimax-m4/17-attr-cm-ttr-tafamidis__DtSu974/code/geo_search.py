import sys,requests,json,urllib.parse,time
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
terms=['transthyretin amyloidosis','ATTR cardiomyopathy','cardiac amyloidosis transthyretin','TTR amyloidosis heart','transthyretin cardiomyopathy']
for term in terms:
 r=requests.get(base+'esearch.fcgi',params={'db':'gds','term':term,'retmax':100,'retmode':'json'},timeout=60)
 print('\nTERM',term,r.status_code,r.text[:2000]); time.sleep(1)
