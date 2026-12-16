import sys; sys.path.insert(0,'/app/analysis'); import net
import requests, time
queries = {
 'asthma_human': '("asthma"[Title/Abstract] OR asthma[MeSH Terms]) AND "Homo sapiens"[Organism] AND ("expression profiling by high throughput sequencing"[DataSet Type] OR "expression profiling by array"[DataSet Type])',
 'beclomethasone_human': 'beclomethasone[All Fields] AND ("Homo sapiens"[Organism] OR human[All Fields]) AND ("expression profiling by high throughput sequencing"[DataSet Type] OR "expression profiling by array"[DataSet Type])',
 'nos2_beclomethasone': 'NOS2[All Fields] AND beclomethasone[All Fields]',
}
for name,q in queries.items():
    r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi', params={'db':'gds','term':q,'retmax':100,'retmode':'json'},timeout=60)
    r.raise_for_status(); ids=r.json()['esearchresult']['idlist']
    print('\n###',name,len(ids),ids[:20])
    if ids:
      time.sleep(.4)
      s=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids[:100]),'retmode':'json'},timeout=60)
      s.raise_for_status(); res=s.json()['result']
      for i in ids[:100]:
        x=res.get(i,{})
        print(i,'|',x.get('accession'),'|',x.get('title'),'| n=',x.get('n_samples'),'|',x.get('gdstype'))
    open(f'/app/analysis/data/{name}_ids.txt','w').write('\n'.join(ids))
