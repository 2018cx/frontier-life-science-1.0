import requests, concurrent.futures, re, json
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from pathlib import Path
p=Path('analysis')
keys=['P06280','P17050','P04062','P16278','P10253'] # GLA,NAGA,GBA1,GLB1,GAA
sess=requests

def mapping(k):
 r=sess.get(f'https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/{k}',timeout=20); r.raise_for_status(); (p/f'{k}.json').write_bytes(r.content); return k,r.json()[k]
with concurrent.futures.ThreadPoolExecutor(5) as e: mapped=dict(e.map(mapping,keys))
def lig(k):
 r=sess.get(f'https://www.ebi.ac.uk/pdbe/api/pdb/entry/ligand_monomers/{k}',timeout=20); r.raise_for_status(); return k,sorted({x['chem_comp_id'] for x in r.json()[k]})
use=sorted({x['pdb_id'] for k in keys[:2] for x in mapped[k]}); print('entry count',len(use),flush=True)
with concurrent.futures.ThreadPoolExecutor(16) as e: ligs=dict(e.map(lig,use))
(p/'catalog.json').write_text(json.dumps(ligs,indent=2));
for k in keys[:2]:
 print(k)
 for pdb in dict.fromkeys(x['pdb_id'] for x in mapped[k]): print(pdb,','.join(ligs[pdb]))
