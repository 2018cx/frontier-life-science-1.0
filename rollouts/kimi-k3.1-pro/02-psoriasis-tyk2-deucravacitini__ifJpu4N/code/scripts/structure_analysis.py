from pathlib import Path
from collections import Counter
import json,warnings,numpy as np
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB import NeighborSearch
warnings.filterwarnings('ignore', category=UserWarning, module='Bio.PDB')
model=MMCIFParser().get_structure('source','/app/data/raw/rcsb/6NZP.cif')[0]
chain=model['A']
ligands=[r for r in chain.get_residues() if r.resname=='LB7']
assert len(ligands)==1
lig=ligands[0]
print('LB7 chain A counts',Counter(atom.element for atom in lig.get_atoms()))
assert lig['C6'].element=='C'
# Hydrogen labels are modeled coordinates, not direct isotope-sensitive observations.
print('N methyl connected atom IDs in text C6 neighbors H1 H2 H3')
protein=[a for res in chain.get_residues() if res.id[0]==' ' for a in res.get_atoms() if a.element!='D']
neighbours=NeighborSearch(protein)
# demonstrated closest contacts to specified atom IDs in the parent analogue, not claimed exact isotopologue bond detail
for atom_id in ['N2','N3','O1']:
 atom=lig[atom_id]
 pairs=sorted([(other,other-atom) for other in neighbours.search(atom.coord,5)],key=lambda x:x[1])[:5]
 print('contacts',atom_id,[(other.parent.resname,other.parent.id[1],other.id,float(round(d,3))) for other,d in pairs])
# Check that deposited element records contain no deuterium labels.
assert not any(a.element=='D' for a in lig.get_atoms())
print('CCD formula C20H22N8O3 and ordinary N-CH3 records identify the parent; coordinates alone are not isotope-sensitive.')
