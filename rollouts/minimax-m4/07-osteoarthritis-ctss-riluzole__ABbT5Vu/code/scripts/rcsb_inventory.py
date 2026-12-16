import dns_patch, requests, json, time
from concurrent.futures import ThreadPoolExecutor
ids=[x['identifier'] for x in json.load(open('/app/analysis/structures/rcsb_search.json'))['result_set']]
def one(i):
    out={'id':i}
    try:
        e=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{i}',timeout=30).json()
        out['resolution']=(e.get('rcsb_entry_info') or {}).get('resolution_combined')
        out['method']=(e.get('exptl') or [{}])[0].get('method')
        out['title']=(e.get('struct') or {}).get('title')
        out['entity_ids']=(e.get('rcsb_entry_container_identifiers') or {}).get('non_polymer_entity_ids',[])
        lig=[]
        for n in out['entity_ids']:
            x=requests.get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{i}/{n}',timeout=30).json()
            c=x.get('pdbx_entity_nonpoly') or {}
            lig.append((n,c.get('comp_id'),c.get('name')))
        out['ligands']=lig
        out['polymer_ids']=(e.get('rcsb_entry_container_identifiers') or {}).get('polymer_entity_ids',[])
    except Exception as ex: out['error']=repr(ex)
    return out
with ThreadPoolExecutor(max_workers=8) as ex:
    rows=list(ex.map(one,ids))
json.dump(rows,open('/app/analysis/results/rcsb_ctss_inventory.json','w'),indent=1)
for x in rows:
    print(x['id'],x.get('resolution'),x.get('method'),';'.join(f'{a}:{b}:{c}' for a,b,c in x.get('ligands',[])),x.get('title'),x.get('error',''))
