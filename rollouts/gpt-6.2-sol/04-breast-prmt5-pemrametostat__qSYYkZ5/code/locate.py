import json,requests,concurrent.futures
from pathlib import Path
out=Path('/app/analysis/logs'); out.mkdir(exist_ok=True)
searches={'geo_drug':('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',{'db':'gds','term':'(GSK3326595 OR EPZ015938 OR pemrametostat)','retmode':'json','retmax':100}),'geo_rb':('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',{'db':'gds','term':'(PRMT5 AND (RB1 OR retinoblastoma) AND breast)','retmode':'json','retmax':100}),'prism':('https://api.figshare.com/v2/articles/12357047',{}),'aid_manifest':('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/90241742/assaysummary/CSV',{}),'mapdiff':('https://www.ebi.ac.uk/pdbe/coordinates/files/9mgl_diff.ccp4',{}),'rnas':('https://api.figshare.com/v2/articles/27993248',{}),'geo_drug_ebi':('https://www.ebi.ac.uk/biostudies/api/v1/search',{'query':'GSK3326595 OR EPZ015938 OR pemrametostat','type':'study','pageSize':'30'}),'geo_rb_ebi':('https://www.ebi.ac.uk/biostudies/api/v1/search',{'query':'PRMT5 AND RB1 AND breast','type':'study','pageSize':'30'})}
def f(i):
 k,(u,params)=i
 try:
  r=requests.get(u,params=params,timeout=30);print(k,r.status_code,len(r.content),flush=True)
  if r.ok:
   (out/k).write_bytes(r.content)
   if k in ('geo_drug','geo_rb'):print(k,r.json()['esearchresult'],flush=True)
   if k.endswith('_ebi'):print(k,[(y['accession']) for y in r.json().get('hits',[])],flush=True)
   if k=='prism':print(k,r.json()['title'],[(x['name'],x['id'],x['size']) for x in r.json()['files']],flush=True)
 except Exception as ex:print(k,ex,flush=True)
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(f,searches.items()))
