from pathlib import Path
import requests,json,concurrent.futures,gzip, collections
D=Path('/app/data/raw'); U='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
variants=['Arg403Gln','Arg453Cys','Arg719Trp','Arg663His','Val606Met','Gly741Arg']
def run(v):
 z=requests.get(U+'esearch.fcgi',params={'db':'clinvar','term':f'MYH7[gene] AND {v}','retmode':'json','retmax':40},timeout=25); print(v,z.status_code,z.json()['esearchresult']['idlist']);
 return v,z.json()['esearchresult']['idlist']
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as e:ids=dict(e.map(run,variants))
(D/'clinvar_search.json').write_text(json.dumps(ids))
a=set().union(*map(set,ids.values()));
if a:
 r=requests.get(U+'efetch.fcgi',params={'db':'clinvar','id':','.join(sorted(a)),'rettype':'vcv','retmode':'xml'},timeout=60);r.raise_for_status(); print('vcv xml',len(r.content),r.content[:200]); (D/'example_vcvs.xml.gz').write_bytes(gzip.compress(r.content));
