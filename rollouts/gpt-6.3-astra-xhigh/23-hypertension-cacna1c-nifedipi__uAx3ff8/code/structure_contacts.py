"""Heavy-atom proximity calculation for nifedipine in rabbit Cav1.1 PDB 6JP5."""
from pathlib import Path
import json, requests, numpy as np
from Bio.PDB import MMCIFParser
base=Path('/app/analysis/data/structures');out=Path('/app/analysis/results')
pdb=base/'6JP5.cif'
if not pdb.exists():
    r=requests.get('https://files.rcsb.org/download/6JP5.cif',timeout=90);r.raise_for_status();pdb.write_bytes(r.content)
meta=requests.get('https://data.rcsb.org/rest/v1/core/entry/6JP5',timeout=30).json()
cc=requests.get('https://data.rcsb.org/rest/v1/core/chemcomp/C5U',timeout=30).json()
model=MMCIFParser(QUIET=True).get_structure('6JP5',str(pdb))[0]
lig=[r for r in model.get_residues() if r.resname=='C5U'][0]
la=[a for a in lig if a.element not in ('H','D')]
contacts=[]
for res in model['A']:
    if res.id[0].strip(): continue
    atoms=[a for a in res if a.element not in ('H','D')]
    if not atoms: continue
    d=float(min(np.linalg.norm(a.coord-b.coord) for a in atoms for b in la))
    if d<5.0:
        contacts.append({'author_residue_number':int(res.id[1]),'residue':res.resname,'min_heavy_atom_distance_A':round(d,3)})
result={'pdb':'6JP5','title':meta.get('struct',{}).get('title'),'resolution_A':meta.get('rcsb_entry_info',{}).get('resolution_combined'),
        'ligand_comp_id':'C5U','ligand_name':cc.get('chem_comp',{}).get('name'),'formula':cc.get('chem_comp',{}).get('formula'),
        'ligand_heavy_atom_count':len(la),'protein_chain':'A','chain_protein_description':requests.get('https://data.rcsb.org/rest/v1/core/polymer_entity/6JP5/1',timeout=30).json().get('rcsb_polymer_entity',{}).get('pdbx_description'),
        'contact_cutoff_A':5.0,'contact_residues':contacts,
        'interpretation_limit':'Direct structural occupancy is observed for rabbit Cav1.1 (CACNA1S). This alone does not establish binding to CACNA1C/Cav1.2.'}
(out/'6JP5_nifedipine_contacts.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
