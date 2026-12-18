import requests, json, time

def geo_search(term, n=20):
    r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi', params={'db':'gds','term':term,'retmax':n,'retmode':'json'}, timeout=40)
    r.raise_for_status()
    ids=r.json()['esearchresult']['idlist']
    if not ids: return []
    s=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi', params={'db':'gds','id':','.join(ids),'retmode':'json'}, timeout=40)
    s.raise_for_status()
    out=[]
    for i in ids:
        x=s.json()['result'].get(i,{})
        out.append({'uid':i,'accession':x.get('accession'),'title':x.get('title'),'type':x.get('gdstype'),'n':x.get('n_samples'),'gpl':x.get('gpl'),'summary':x.get('summary')})
    return out

terms = {
 'asm_asthma': '("airway smooth muscle"[All Fields] OR "ASM"[All Fields]) AND asthma[All Fields] AND ("Homo sapiens"[Organism]) AND ("gse"[Filter])',
 'asm_salbutamol': '("airway smooth muscle"[All Fields] OR "ASM"[All Fields]) AND (salbutamol[All Fields] OR albuterol[All Fields]) AND ("Homo sapiens"[Organism]) AND ("gse"[Filter])',
 'lung_sc_asthma': 'asthma[All Fields] AND "single cell"[All Fields] AND lung[All Fields] AND ("Homo sapiens"[Organism]) AND ("gse"[Filter])',
 'gtex_lung': 'GTEx[All Fields] AND lung[All Fields] AND ("gse"[Filter])'
}
allout={}
for name,term in terms.items():
    try:
        allout[name]=geo_search(term,25)
    except Exception as e:
        allout[name]={'error':repr(e)}
    time.sleep(0.4)
with open('/app/analysis/geo_discovery.json','w') as f: json.dump(allout,f,indent=2)
for k,v in allout.items():
    print('\n##',k)
    if isinstance(v,dict): print(v); continue
    for x in v: print(x['accession'], x['n'], x['title'])
