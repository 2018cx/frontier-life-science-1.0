import concurrent.futures as cf
import json
from pathlib import Path
import requests

root=Path(__file__).resolve().parent
pdbs=json.loads((root/'human_epas1_search.json').read_text())
print('Human EPAS1 polymer entity hits:',pdbs['total_count'])
name=json.loads((root/'belzutifan_search.json').read_text())
print('RCSB belzutifan text search:',name['total_count'],[r['identifier'] for r in name['result_set']])
pdbe=json.loads((root/'72Q_entries.json').read_text())
print('PDBe entries for 72Q:',[r['pdb_id'] for r in pdbe['72Q']])
inv=(root/'logs/pdb_inventory.txt').read_text().splitlines()
ids={i.split(' ',1)[0] for i in inv}
assert ids=={x['identifier'].split('_')[0] for x in pdbs['result_set']}
cs=sorted({c for line in inv for c in line.rsplit(' ',1)[-1].split(',') if c})
key=json.loads((root/'72Q.json').read_text())['rcsb_chem_comp_descriptor']['InChIKey']

def query(c):
    r=requests.get(f'https://data.rcsb.org/rest/v1/core/chemcomp/{c}',timeout=30)
    r.raise_for_status()
    q=r.json()
    return c,q.get('rcsb_chem_comp_descriptor',{}).get('InChIKey'),q['chem_comp']['name']

with cf.ThreadPoolExecutor(max_workers=10) as pool:
    rows=list(pool.map(query,cs))
for row in rows: print(*row,sep='\t')
print('Unique nonpolymer codes in human mapped records:',len(rows))
print('Exact InChIKey matches:',[c for c,k,_ in rows if k==key])
print('Matches to connectivity block:',[c for c,k,_ in rows if k and k.split('-')[0]==key.split('-')[0]])
