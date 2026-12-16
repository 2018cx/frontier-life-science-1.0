import sys, time
sys.path.insert(0, '/app/analysis/scripts')
import dnsutil
import requests
queries = [
    'melanoma vemurafenib biopsy before after treatment',
    'melanoma BRAF inhibitor paired biopsy RNA',
    'melanoma PLX4032 early treatment biopsy',
    'BRAF V600E melanoma vemurafenib RNA-seq patient',
    'melanoma BRAF inhibitor on-treatment biopsy',
    'melanoma BRAF inhibitor patient tumor biopsy expression',
]
s = requests.Session()
for q in queries:
    for attempt in range(4):
        try:
            r = s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',
                      params={'db':'gds','term':q,'retmode':'json','retmax':100}, timeout=60)
            r.raise_for_status(); break
        except Exception as e:
            print('retry', q, e); time.sleep(2+attempt*2)
    ids = r.json()['esearchresult']['idlist']
    print('\nQUERY:', q, '\nIDS:', ','.join(ids))
    if ids:
        time.sleep(0.5)
        r = s.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',
                  params={'db':'gds','id':','.join(ids),'retmode':'json'}, timeout=60)
        result = r.json()['result']
        for i in ids:
            x = result.get(i,{})
            print(i, x.get('accession'), x.get('n_samples'), x.get('title'))
    time.sleep(0.5)
