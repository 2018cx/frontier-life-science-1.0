#!/usr/bin/env python3
"""Cross-check pocket contacts with Biopython's independent mmCIF parser."""
from pathlib import Path
import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser
from scipy.spatial.distance import cdist

root = Path('/app')
structure = MMCIFParser(QUIET=True).get_structure('7W80', root / 'data/structure/7W80.cif')
model = structure[0]
ligand = [r for r in model['B'] if r.get_resname() == '72Q'][0]
ligand_atoms = [a for a in ligand if a.element != 'H']
ligand_xyz = np.array([a.coord for a in ligand_atoms])

rows = []
for chain in model:
    if chain.id not in ('A', 'B'):
        continue
    for residue in chain:
        if residue.get_resname() == '72Q' or residue.get_resname() == 'HOH':
            continue
        atoms = [a for a in residue if a.element != 'H']
        if not atoms:
            continue
        xyz = np.array([a.coord for a in atoms])
        distances = cdist(xyz, ligand_xyz)
        for i, atom in enumerate(atoms):
            for j, distance in enumerate(distances[i]):
                if distance <= 4.5:
                    rows.append((chain.id, residue.id[1], residue.get_resname(),
                                 atom.get_id(), ligand_atoms[j].get_id(), distance))
check = pd.DataFrame(rows, columns=['chain', 'resseq', 'resname', 'atom',
                                    'ligand_atom', 'distance'])
# The primary analysis stores the closest ligand atom for each protein atom.
check = check.sort_values('distance').drop_duplicates(
    ['chain', 'resseq', 'resname', 'atom'], keep='first')
original = pd.read_csv(root / 'analysis/7W80_pocket_atom_contacts.csv')
original_keyed = original[['protein_chain', 'protein_resseq', 'protein_resname',
                           'protein_atom', 'ligand_atom', 'distance_A']].copy()
original_keyed.columns = check.columns
# Compare all contact identities, then require sub-milliangstrom numerical
# agreement between the two parsers (floating-point coordinates can differ).
sort_keys = ['chain', 'resseq', 'resname', 'atom', 'ligand_atom']
check = check.sort_values(sort_keys).reset_index(drop=True)
original_keyed = original_keyed.sort_values(sort_keys).reset_index(drop=True)
assert check[sort_keys].equals(original_keyed[sort_keys])
distance_discrepancy = float(np.max(np.abs(check.distance - original_keyed.distance)))
assert distance_discrepancy < 0.001, distance_discrepancy
assert check.chain.value_counts().to_dict() == {'B': len(check)}
his = check[(check.resseq == 293) & (check.atom == 'ND1') &
            (check.ligand_atom == 'O1')].distance.iloc[0]
print('Independent Biopython/SciPy contact check: PASS')
print('Protein atoms with closest contact within 4.5 A:', len(check))
print('HIF-2alpha residues:', check[['resseq', 'resname']].drop_duplicates().shape[0])
print('ARNT contacts:', int((check.chain == 'A').sum()))
print('His293 ND1--ligand O1 distance (A):', his)
print('Maximum inter-parser distance discrepancy (A):', distance_discrepancy)
