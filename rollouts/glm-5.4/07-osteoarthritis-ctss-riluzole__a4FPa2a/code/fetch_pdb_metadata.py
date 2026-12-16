import requests,json,concurrent.futures,pathlib
ids=[x['identifier'] for x in json.load(open('/app/data/ctss_description_search.json'))['result_set']]
out=pathlib.Path('/app/data/pdb_metadata');out.mkdir(exist_ok=True)
def get(pdb):
 try:
  r=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{pdb}',timeout=30);r.raise_for_status()
  (out/f'{pdb}.json').write_text(r.text)
  j=r.json(); info=j.get('rcsb_entry_info',{})
  return (pdb,j['struct']['title'],info.get('nonpolymer_entity_count'),info.get('resolution_combined'))
 except Exception as e:return(pdb,str(e))
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
 for x in ex.map(get,ids):print(x)
