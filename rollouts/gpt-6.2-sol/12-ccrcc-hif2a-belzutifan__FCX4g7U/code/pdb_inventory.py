import concurrent.futures as cf
import json
from pathlib import Path
import requests

base=Path(__file__).resolve().parent
search=json.loads((base/'human_epas1_search.json').read_text())
ids=sorted({x['identifier'].split('_')[0] for x in search['result_set']})

def fetch(pdb):
    url=f'https://data.rcsb.org/rest/v1/core/entry/{pdb}'
    resp=requests.get(url,timeout=25)
    resp.raise_for_status()
    d=resp.json()
    ls=[]
    for i in d['rcsb_entry_container_identifiers'].get('non_polymer_entity_ids',[]):
        q=requests.get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb}/{i}',timeout=25)
        q.raise_for_status()
        ls.append(q.json()['pdbx_entity_nonpoly']['comp_id'])
    print(pdb, '/'.join(x['method'] for x in d.get('exptl', []) or [{'method': d.get('rcsb_entry_info', {}).get('experimental_method', 'not-labelled') }]), ','.join(ls), flush=True)

with cf.ThreadPoolExecutor(max_workers=12) as pool:
    list(pool.map(fetch, ids))
