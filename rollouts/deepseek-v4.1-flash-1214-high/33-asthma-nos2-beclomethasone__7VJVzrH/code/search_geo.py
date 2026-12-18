import requests, json, re, time
queries = {
 'asthma_transcriptome': '(asthma[Title] AND (RNA-seq[All Fields] OR expression[All Fields])) AND gse[ETYP]',
 'severe_asthma': '(severe asthma[All Fields]) AND gse[ETYP]',
 'nos2_asthma': '(NOS2[All Fields] AND asthma[All Fields]) AND gse[ETYP]',
 'beclomethasone': '(beclomethasone[All Fields] OR beclometasone[All Fields] OR glucocorticoid[All Fields]) AND expression[All Fields] AND gse[ETYP]',
}
for label,term in queries.items():
 r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'gds','term':term,'retmax':100,'retmode':'json'},timeout=30)
 ids=r.json()['esearchresult']['idlist']
 out=[]
 if ids:
  s=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=30).json()['result']
  for i in ids:
   x=s[i]
   if x.get('entrytype')=='GSE':
    out.append({k:x.get(k) for k in ['accession','title','summary','gsmcount','n_samples','gdstype','phenotypes','taxon','suppfile']})
 json.dump(out,open(f'/app/analysis/geo_{label}.json','w'),indent=2)
 print('\n##',label,len(out))
 for x in out[:20]: print(x['accession'],x['gsmcount'],x['title'][:150])
