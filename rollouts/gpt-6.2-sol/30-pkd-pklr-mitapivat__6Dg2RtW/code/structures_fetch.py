from pathlib import Path
import requests,json
from concurrent.futures import ThreadPoolExecutor
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from io import StringIO
root=Path('data')
ids=sorted(set(i['pdb_id'] for i in json.loads((root/'rcsbpk').read_text())['P30613']))
def get(i):
 p=root/(i+'.cif')
 try:
  if not p.exists():
   r=requests.get(f'https://files.rcsb.org/download/{i}.cif',timeout=15);r.raise_for_status();p.write_bytes(r.content)
  d=MMCIF2Dict(str(p));hit=[(a,b) for a,b in zip(d.get('_chem_comp.id',[]),d.get('_chem_comp.formula',[])) if b=='C24 H26 N4 O3 S'];return (i,hit)
 except Exception as e: return (i,str(e))
with ThreadPoolExecutor(16) as e:
 rows=list(e.map(get,ids))
print('queried PKLR structures',len(rows));print('hits or failures:',[x for x in rows if x[1]])
