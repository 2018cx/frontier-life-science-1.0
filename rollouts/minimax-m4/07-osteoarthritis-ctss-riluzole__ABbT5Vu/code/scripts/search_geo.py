import dns_patch
import requests, urllib.parse, json, sys, time
queries = [
    'osteoarthritis cartilage single cell RNA seq',
    'osteoarthritis chondrocyte single-cell',
    'osteoarthritis cartilage transcriptomics',
    'human osteoarthritis cartilage',
]
out=[]
for q in queries:
    u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?'+urllib.parse.urlencode({'db':'gds','term':q,'retmode':'json','retmax':100})
    j=requests.get(u,timeout=30).json()
    ids=j['esearchresult']['idlist']
    out.append((q,j['esearchresult']['count'],ids))
    print('\nQUERY',q,'count',j['esearchresult']['count'],'ids',','.join(ids[:50]))
    time.sleep(.4)
ids=sorted({x for _,_,xs in out for x in xs})
for i in range(0,len(ids),100):
    u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?'+urllib.parse.urlencode({'db':'gds','id':','.join(ids[i:i+100]),'retmode':'json'})
    j=requests.get(u,timeout=30).json()['result']
    for uid in j['uids']:
        x=j[uid]
        print('\t'.join([uid,x.get('accession',''),x.get('gdstype',''),str(x.get('n_samples','')),x.get('title','')]))
