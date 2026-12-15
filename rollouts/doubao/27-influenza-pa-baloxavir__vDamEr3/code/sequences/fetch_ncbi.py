import json, time, urllib.request, urllib.parse, os
os.chdir(os.path.dirname(__file__))

def esearch(term, retmax=2000):
    ids=[]; retstart=0
    while True:
        q=urllib.parse.urlencode({'db':'protein','term':term,'retmax':500,'retstart':retstart,'retmode':'json'})
        for attempt in range(5):
            try:
                with urllib.request.urlopen('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?'+q, timeout=60) as r:
                    j=json.load(r); break
            except Exception as e:
                print('retry esearch',e); time.sleep(3)
        ids += j['esearchresult']['idlist']
        total=int(j['esearchresult']['count'])
        retstart += 500
        if retstart>=total: break
        time.sleep(0.4)
    return ids[:total], total

def efetch(ids, out):
    with open(out,'w') as fh:
        for i in range(0,len(ids),150):
            batch=','.join(ids[i:i+150])
            q=urllib.parse.urlencode({'db':'protein','id':batch,'rettype':'fasta','retmode':'text'})
            for attempt in range(5):
                try:
                    with urllib.request.urlopen('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?'+q, timeout=120) as r:
                        fh.write(r.read().decode()); break
                except Exception as e:
                    print('retry efetch',e); time.sleep(4)
            time.sleep(0.5)
    print('wrote',out)

for sp,term,out in [
 ('A','Influenza A virus[Organism] AND polymerase acidic protein[Protein Name] AND 700:770[SLEN]','ncbi_PA_A.fasta'),
 ('B','Influenza B virus[Organism] AND polymerase acidic protein[Protein Name] AND 700:780[SLEN]','ncbi_PA_B.fasta')]:
    ids,total=esearch(term)
    print(sp,'total',total,'ids',len(ids),'unique',len(set(ids)))
    efetch(ids,out)
