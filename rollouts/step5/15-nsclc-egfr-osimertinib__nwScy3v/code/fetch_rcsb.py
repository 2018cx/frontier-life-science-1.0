import json, pathlib, urllib.request, concurrent.futures, time
base=pathlib.Path('/app/data/raw/rcsb')
ids=[x['identifier'] for x in json.load(open('/app/data/raw/rcsb_osimertinib_search.json'))['result_set']]
def fetch(pdb):
    out={}
    for kind,url in [('entry',f'https://data.rcsb.org/rest/v1/core/entry/{pdb}'),('polymer',f'https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/1')]:
        try: out[kind]=json.load(urllib.request.urlopen(url,timeout=60))
        except Exception as e: out[kind]={'error':str(e)}
    (base/f'{pdb}.json').write_text(json.dumps(out,indent=2))
    try:
        data=urllib.request.urlopen(f'https://files.rcsb.org/download/{pdb}.cif',timeout=60).read()
        (base/f'{pdb}.cif').write_bytes(data)
    except Exception as e: print(pdb,'CIF error',e)
    d=out['entry']
    p=out['polymer']
    print(pdb, d.get('struct',{}).get('title'), '|', d.get('rcsb_entry_container_identifiers',{}).get('non_polymer_entity_ids'), '|', p.get('rcsb_polymer_entity',{}).get('pdbx_description'), '|', p.get('rcsb_polymer_entity_container_identifiers',{}).get('uniprot_ids'), flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
    list(ex.map(fetch,ids))
