import sys, json, time, requests
sys.path.insert(0,'/app/analysis/scripts')
from netutil import install_dns_map
install_dns_map()
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
queries={
 'asthma_airway_expression':'asthma AND (airway OR bronchial OR sputum OR epithelial OR biopsy) AND Homo sapiens[Organism] AND GSE[Entry Type]',
 'asthma_severity':'asthma AND (severe OR severity OR exacerbation OR corticosteroid) AND Homo sapiens[Organism] AND GSE[Entry Type]',
 'beclomethasone':'(beclomethasone OR beclometasone OR "beclomethasone dipropionate") AND Homo sapiens[Organism] AND GSE[Entry Type]',
 'nos2_asthma':'(NOS2 OR iNOS OR "inducible nitric oxide synthase") AND asthma AND Homo sapiens[Organism] AND GSE[Entry Type]',
}
allids=[]
for name,q in queries.items():
    r=requests.get(base+'esearch.fcgi',params={'db':'gds','term':q,'retmax':1000,'retmode':'json'},timeout=60)
    r.raise_for_status(); d=r.json()['esearchresult']
    print(name,'count',d['count'],'returned',len(d['idlist']))
    json.dump(d,open(f'/app/analysis/metadata/{name}_esearch.json','w'),indent=2)
    allids += d['idlist']; time.sleep(.4)
allids=sorted(set(allids))
print('unique IDs',len(allids))
for i in range(0,len(allids),100):
    ids=','.join(allids[i:i+100])
    r=requests.get(base+'esummary.fcgi',params={'db':'gds','id':ids,'retmode':'json'},timeout=60)
    r.raise_for_status(); d=r.json()['result']
    for uid in d.get('uids',[]):
        x=d[uid]
        rec={'uid':uid,'accession':x.get('accession'),'title':x.get('title'),'summary':x.get('summary'),'taxon':x.get('taxon'),'entrytype':x.get('entrytype'),'n_samples':x.get('n_samples'),'gpl':x.get('gpl'),'suppfile':x.get('suppfile'),'ftplink':x.get('ftplink'),'pubmedids':x.get('pubmedids')}
        json.dump(rec,open(f'/app/analysis/metadata/gds_{uid}.json','w'),indent=2)
    time.sleep(.4)
print('summaries saved')
