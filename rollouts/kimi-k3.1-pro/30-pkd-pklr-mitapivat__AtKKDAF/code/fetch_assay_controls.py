from pathlib import Path
import requests,json,time
root=Path('/app/data/raw/pubchem')
aids=[2061040,2061039,1881889,2090604,2129039,2129049]
for aid in aids:
 for suffix,url in [('description',f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/description/JSON'),('data',f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/JSON')]:
  try:
   r=requests.get(url,timeout=90);(root/f'{aid}_{suffix}.json').write_bytes(r.content)
   print(aid,suffix,r.status_code,len(r.content),flush=True)
  except Exception as e:print(aid,e)
for term in ['"pyruvate kinase" AND "activation"','"pyruvate kinase R"','"AG-348" AND activat*','"PKR" AND "AC50"']:
 r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'pcassay','term':term,'retmode':'json','retmax':500},timeout=90)
 print('search',term,r.status_code,r.text[:300],flush=True)
 if r.status_code!=200:continue
 ids=r.json()['esearchresult']['idlist']
 if not ids:continue
 q=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'pcassay','id':','.join(ids),'retmode':'json'},timeout=120)
 s=q.json()['result']
 for uid in ids:
  name=s[uid].get('assayname','')
  if any(w in name.lower() for w in ['kinase-r','kinase r','pklr','pk-r','pkr ','ag-348']): print('CANDIDATE',uid,name)
 time.sleep(1)
