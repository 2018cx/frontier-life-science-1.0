import json, time, urllib.request, urllib.parse, os
os.chdir(os.path.dirname(__file__))
def get(url, tries=6):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=90) as r: return r.read()
        except Exception as e:
            print('retry',e); time.sleep(2*(i+1))
    raise RuntimeError(url)
term='Influenza B virus[Organism] AND PA[Gene Name] AND 700:780[SLEN]'
ids=[]
for start in range(0,1200,500):
    q=urllib.parse.urlencode({'db':'protein','term':term,'retmax':500,'retstart':start,'retmode':'json'})
    j=json.loads(get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?'+q))
    ids += j['esearchresult']['idlist']
    if start+500 >= int(j['esearchresult']['count']): break
    time.sleep(0.5)
ids=list(dict.fromkeys(ids))[:1200]
print('B gene-name ids fetched:',len(ids))
with open('ncbi_PA_B_gene.fasta','w') as fh:
    for i in range(0,len(ids),100):
        q=urllib.parse.urlencode({'db':'protein','id':','.join(ids[i:i+100]),'rettype':'fasta','retmode':'text'})
        fh.write(get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?'+q).decode())
        time.sleep(0.5)
print('done')
