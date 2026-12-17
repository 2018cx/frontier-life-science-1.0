import requests, concurrent.futures, json
from pathlib import Path
out=Path('/app/analysis/discovery');out.mkdir(exist_ok=True)
jobs={
 'dc_adrenergic':('https://api.datacite.org/dois',{'query':'adrenergic','resource-type-id':'dataset','page[size]':100}),
 'dc_bronchodilation':('https://api.datacite.org/dois',{'query':'bronchodilation','page[size]':100}),
 'dc_bronchodilator':('https://api.datacite.org/dois',{'query':'bronchodilator','page[size]':100}),
 'dc_airway_title':('https://api.datacite.org/dois',{'query':'titles.title:"airway smooth muscle"','page[size]':100}),
 'pc_adrb2':('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',{'db':'pcassay','term':'ADRB2 NOT ChEMBL[SourceName]','retmode':'json','retmax':100}),
 'pc_adrb1':('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',{'db':'pcassay','term':'ADRB1 NOT ChEMBL[SourceName]','retmode':'json','retmax':100}),
 'pdb_7dhi':('https://files.rcsb.org/download/7DHI.cif',{}),
 'pdb_2y04':('https://files.rcsb.org/download/2Y04.cif',{}),
 'pdb_6h7m':('https://files.rcsb.org/download/6H7M.cif',{}),
}
def run(k,job):
 try:
  r=requests.get(job[0],params=job[1],timeout=60);(out/(k+('.cif' if k.startswith('pdb') else '.json'))).write_bytes(r.content)
  if k.startswith('dc'):
   data=r.json();print(k,r.status_code,'total',data.get('meta',{}).get('total')); print('\n'.join(str((x['id'],[t['title'] for t in x['attributes']['titles']],x['attributes']['url'])) for x in data.get('data',[]) if not any(w in x['attributes']['url'] for w in ['vivli','zenodo.org/doi'])))
  else:print(k,r.status_code,r.text[:3500] if not k.startswith('pdb') else len(r.content))
 except Exception as e: print(k,repr(e))
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:list(ex.map(lambda kv:run(*kv),jobs.items()))
