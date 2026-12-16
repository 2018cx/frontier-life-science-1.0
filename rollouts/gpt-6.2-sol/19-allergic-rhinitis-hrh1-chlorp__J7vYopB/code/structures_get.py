import concurrent.futures, json, requests
from pathlib import Path
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
ids=sorted({x['pdb_id'] for x in json.load(open('pdbe.json'))['P35367']})
def get(pid):
 p=Path(pid+'.cif'); r=requests.get(f'https://files.rcsb.org/download/{pid}.cif',timeout=30);r.raise_for_status(); p.write_bytes(r.content)
 d=MMCIF2Dict(str(p));print(pid, d.get('_pdbx_entity_nonpoly.name'),d.get('_pdbx_entity_nonpoly.comp_id'))
with concurrent.futures.ThreadPoolExecutor() as pool: list(pool.map(get,ids))
