import json
import pathlib

import gemmi
import numpy as np
import pandas as pd
from Bio import Align
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

DATA = pathlib.Path('/app/analysis/data')
OUT = pathlib.Path('/app/analysis/outputs')

def atom_records(pdb_id):
    cif = MMCIF2Dict(str(DATA / f'{pdb_id}.cif'))
    keys = ['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_alt_id', 'label_comp_id', 'label_asym_id', 'label_entity_id', 'label_seq_id', 'pdbx_PDB_ins_code', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'occupancy', 'B_iso_or_equiv', 'auth_seq_id', 'auth_comp_id', 'auth_asym_id', 'auth_atom_id', 'pdbx_PDB_model_num']
    records = []
    for values in zip(*(cif[f'_atom_site.{key}'] for key in keys)):
        row = dict(zip(keys, values))
        if row['pdbx_PDB_model_num'] != '1' or row['type_symbol'] in ('H', 'D'):
            continue
        if row['label_alt_id'] not in ('.', 'A'):
            continue
        row['xyz'] = np.array([float(row['Cartn_x']), float(row['Cartn_y']), float(row['Cartn_z'])])
        records.append(row)
    return cif, records

def distance(first, second):
    return float(np.linalg.norm(first - second))

contact_rows = []
ligand_rows = []
structure_rows = []
for pdb_id in ['1EQG', '4PH9', '4RS0', '8ET0']:
    cif, atoms = atom_records(pdb_id)
    entry = json.loads((DATA / f'{pdb_id}_entry.json').read_text())
    resolution = float(entry['rcsb_entry_info']['resolution_combined'][0])
    ligand_atoms = [atom for atom in atoms if atom['label_comp_id'] == 'IBP']
    ligand_chains = sorted(set(atom['label_asym_id'] for atom in ligand_atoms))
    map_path = DATA / f'{pdb_id.lower()}.ccp4'
    density_map = gemmi.read_ccp4_map(str(map_path)) if map_path.exists() else None
    protein_atoms = [atom for atom in atoms if atom['group_PDB'] == 'ATOM']
    for ligand_chain in ligand_chains:
        ligand = [atom for atom in ligand_atoms if atom['label_asym_id'] == ligand_chain]
        candidates = []
        for protein_chain in sorted(set(atom['auth_asym_id'] for atom in protein_atoms)):
            partner = [atom for atom in protein_atoms if atom['auth_asym_id'] == protein_chain]
            minimum = min(distance(first['xyz'], second['xyz']) for first in ligand for second in partner)
            candidates.append((minimum, protein_chain))
        nearest_distance, protein_chain = min(candidates)
        partner = [atom for atom in protein_atoms if atom['auth_asym_id'] == protein_chain]
        pocket = [atom for atom in partner if min(distance(atom['xyz'], other['xyz']) for other in ligand) <= 6.0]
        if density_map is not None:
            ligand_density = np.array([density_map.grid.interpolate_value(gemmi.Position(*atom['xyz'])) for atom in ligand], dtype=float)
            pocket_density = np.array([density_map.grid.interpolate_value(gemmi.Position(*atom['xyz'])) for atom in pocket], dtype=float)
        else:
            ligand_density = pocket_density = np.array([np.nan])
        ligand_rows.append({
            'pdb': pdb_id,
            'resolution_A': resolution,
            'ligand_chain': ligand_chain,
            'protein_chain': protein_chain,
            'n_ligand_heavy_atoms': len(ligand),
            'n_protein_pocket_atoms_within_6A': len(pocket),
            'mean_ligand_map_value': float(np.mean(ligand_density)),
            'median_ligand_map_value': float(np.median(ligand_density)),
            'min_ligand_map_value': float(np.min(ligand_density)),
            'fraction_ligand_atoms_map_gt_1': float(np.mean(ligand_density > 1)),
            'mean_pocket_protein_map_value': float(np.mean(pocket_density)),
            'fraction_pocket_protein_atoms_map_gt_1': float(np.mean(pocket_density > 1)),
        })
        residues = {}
        for protein_atom in partner:
            for ligand_atom in ligand:
                separation = distance(protein_atom['xyz'], ligand_atom['xyz'])
                if separation <= 4.5:
                    key = (protein_atom['auth_seq_id'], protein_atom['auth_comp_id'])
                    pair = (separation, protein_atom['auth_atom_id'], ligand_atom['label_atom_id'])
                    if key not in residues or pair[0] < residues[key][0]:
                        residues[key] = pair
        for (residue_number, residue_name), (separation, protein_atom_name, ligand_atom_name) in sorted(residues.items(), key=lambda item: int(item[0][0])):
            contact_rows.append({'pdb': pdb_id, 'protein_chain': protein_chain, 'ligand_chain': ligand_chain, 'residue': residue_name, 'residue_number': int(residue_number), 'min_distance_A': separation, 'protein_atom': protein_atom_name, 'ligand_atom': ligand_atom_name})
        key_numbering = {'1EQG': ['120', '355', '530'], '4PH9': ['121', '356', '531'], '4RS0': ['120', '355', '530'], '8ET0': ['120', '355', '530']}
        for residue_number in key_numbering[pdb_id]:
            key_residues = [atom for atom in partner if atom['auth_seq_id'] == residue_number]
            if key_residues:
                carboxylate = [atom for atom in ligand if atom['label_atom_id'] in ('O1', 'O2')]
                best = min((distance(first['xyz'], second['xyz']), first['auth_comp_id'], first['auth_atom_id'], second['label_atom_id']) for first in key_residues for second in carboxylate)
                structure_rows.append({'pdb': pdb_id, 'protein_chain': protein_chain, 'residue_number': int(residue_number), 'residue': key_residues[0]['auth_comp_id'], 'min_distance_to_IBP_carboxylate_A': best[0], 'protein_atom': best[2], 'ligand_atom': best[3]})

contacts = pd.DataFrame(contact_rows)
ligands = pd.DataFrame(ligand_rows)
key_distances = pd.DataFrame(structure_rows)
contacts.to_csv(OUT / 'ibuprofen_structure_contacts.csv', index=False)
ligands.to_csv(OUT / 'ibuprofen_structure_ligand_density.csv', index=False)
key_distances.to_csv(OUT / 'ibuprofen_structure_key_distances.csv', index=False)

aligner = Align.PairwiseAligner()
aligner.mode = 'global'
aligner.match_score = 2
aligner.mismatch_score = -1
aligner.open_gap_score = -5
aligner.extend_gap_score = -0.5

def sequence(accession):
    return ''.join(json.loads((DATA / f'{accession}.json').read_text())['sequence']['value'].split())

def pdb_sequence(pdb_id, entity_id='1'):
    cif = MMCIF2Dict(str(DATA / f'{pdb_id}.cif'))
    return ''.join(cif['_entity_poly.pdbx_seq_one_letter_code_can'][int(entity_id) - 1].split())

def compare(name, first, second):
    alignment = aligner.align(first, second)[0]
    aligned_first, aligned_second = alignment[0], alignment[1]
    matches = sum(a == b for a, b in zip(aligned_first, aligned_second) if a != '-')
    alignment_columns = sum(a != '-' or b != '-' for a, b in zip(aligned_first, aligned_second))
    mismatches = sum(a != b and a != '-' and b != '-' for a, b in zip(aligned_first, aligned_second))
    return {'comparison': name, 'length_first': len(first), 'length_second': len(second), 'alignment_columns': alignment_columns, 'identical_positions': matches, 'mismatch_positions': mismatches, 'percent_identity_over_aligned_first': 100 * matches / len(first)}

human_cox1 = sequence('P23219')
human_cox2 = sequence('P35354')
sequence_rows = [
    compare('human PTGS1 vs human PTGS2', human_cox1, human_cox2),
    compare('1EQG ovine COX-1 entity vs human PTGS1', pdb_sequence('1EQG'), human_cox1),
    compare('4PH9 murine COX-2 entity vs human PTGS2', pdb_sequence('4PH9'), human_cox2),
    compare('4RS0 murine H90W COX-2 entity vs human PTGS2', pdb_sequence('4RS0'), human_cox2),
]
pd.DataFrame(sequence_rows).to_csv(OUT / 'cyclooxygenase_sequence_comparisons.csv', index=False)
print('LIGAND OCCUPANCY AND MAP DENSITY')
print(ligands.to_string(index=False))
print('\nKEY CARBOXYLATE DISTANCES')
print(key_distances.to_string(index=False))
print('\nSEQUENCE COMPARISONS')
print(pd.DataFrame(sequence_rows).to_string(index=False))
for pdb_id in ['1EQG', '4PH9']:
    subset = contacts[contacts.pdb == pdb_id]
    print(f'\n{pdb_id} CONTACTS <=4.5 A')
    print(subset[['protein_chain', 'ligand_chain', 'residue', 'residue_number', 'min_distance_A', 'protein_atom', 'ligand_atom']].to_string(index=False))
