import net, json, time, xml.etree.ElementTree as ET
q='(asthma[Title]) AND ("Homo sapiens"[Organism]) AND (airway[Title] OR epithelium[Title] OR biopsy[Title] OR brush*[Title] OR lung[Title]) AND gse[Entry Type]'
u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&term='+net.urllib.parse.quote(q)+'&retmax=200&retmode=json'
r=json.loads(net.fetch(u))
ids=r['esearchresult']['idlist']; print('n',len(ids))
time.sleep(0.5)
u2='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&id='+','.join(ids)+'&retmode=json'
s=json.loads(net.fetch(u2))
rows=[]
for i in ids:
    d=s['result'][i]
    rows.append((d.get('accession'),d.get('gdstype'),d.get('n_samples'),d.get('taxon'),d.get('title','')[:110],d.get('gpl')[:20]))
rows.sort()
for r in rows: print('\t'.join(map(str,r)))
json.dump(rows,open('/app/analysis/tables/geo_asthma_search.json','w'))
