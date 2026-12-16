import net, json, time, xml.etree.ElementTree as ET, urllib.parse
def esearch(q, db='gds', n=50):
    u=f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db={db}&term='+urllib.parse.quote(q)+f'&retmax={n}&retmode=json'
    return json.loads(net.fetch(u))['esearchresult']['idlist']
def esum(ids, db='gds'):
    time.sleep(0.4)
    s=json.loads(net.fetch(f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db={db}&id='+','.join(ids)+'&retmode=json'))['result']
    return [s[i] for i in ids]
def show(q):
    ids=esearch(q); print('\n###',q,len(ids))
    for d in esum(ids):
        print('\t'.join(map(str,[d.get('accession'),d.get('gdstype')[:45],d.get('n_samples'),d.get('taxon')[:30],d.get('title','')[:120],str(d.get('gpl'))[:22]])))
show('(NOS2[Title] OR iNOS[Title] OR "nitric oxide synthase"[Title]) AND "Homo sapiens"[Organism] AND gse[Entry Type] AND (knockdown[Title] OR siRNA[Title] OR CRISPR[Title] OR knockout[Title] OR inhibition[Title] OR inhibitor[Title])')
show('(dexamethasone[Title] OR beclomethasone[Title] OR budesonide[Title] OR fluticasone[Title] OR corticosteroid[Title] OR glucocorticoid[Title]) AND (macrophage*[Title] OR monocyte*[Title] OR epithelial*[Title] OR airway*[Title] OR asthma[Title] OR "air-liquid"[Title]) AND "Homo sapiens"[Organism] AND gse[Entry Type]')
show('beclomethasone')
show('(asthma[Title]) AND ("single cell"[Title] OR "single-cell"[Title] OR scRNA[Title]) AND "Homo sapiens"[Organism] AND gse[Entry Type]')
for a in ['GSE4302','GSE63142','GSE45111','GSE1611? ']: pass
ids=[]
for acc in ['GSE4302','GSE63142','GSE45111','GSE43696','GSE40996','GSE52778','GSE94335','GSE7368']:
    r=json.loads(net.fetch(f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&term={acc}[Accession]&retmode=json'))['esearchresult']['idlist']
    ids+=r[:1]
print('\n### named')
for d in esum(ids):
    print('\t'.join(map(str,[d.get('accession'),d.get('gdstype')[:45],d.get('n_samples'),d.get('taxon')[:30],d.get('title','')[:120],str(d.get('gpl'))[:22], d.get('summary','')[:200]])))
