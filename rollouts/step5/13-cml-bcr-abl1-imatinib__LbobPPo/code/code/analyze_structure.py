import json
import math
import pathlib

import gemmi
import numpy as np
import pandas as pd
from Bio import Align
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors


PDB = pathlib.Path('/app/data/pdb')
OUT = pathlib.Path('/app/analysis/outputs/structure')
KEY_RESIDUES = [271, 286, 315, 318, 360, 361, 381, 382, 383, 403]


def atom_position(atom):
    return np.array([atom.pos.x, atom.pos.y, atom.pos.z], dtype=float)


def residue_centroid(residue, atom_names=None):
    positions = [
        atom_position(atom) for atom in residue
        if atom.element.name not in ['H', 'D'] and (atom_names is None or atom.name in atom_names)
    ]
    return np.mean(positions, axis=0)


def map_residues(chain, abl_sequence):
    residues = [residue for residue in chain if gemmi.find_tabulated_residue(residue.name).is_amino_acid()]
    query = ''.join(gemmi.find_tabulated_residue(residue.name).one_letter_code.upper() for residue in residues)
    target = abl_sequence[219:520]
    aligner = Align.PairwiseAligner()
    aligner.mode = 'local'
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -0.5
    alignment = aligner.align(target, query)[0]
    mapping = {}
    for block_index in range(alignment.aligned.shape[1]):
        target_start, target_end = alignment.aligned[0, block_index]
        query_start, query_end = alignment.aligned[1, block_index]
        for offset in range(min(target_end - target_start, query_end - query_start)):
            target_index = int(target_start) + offset
            query_index = int(query_start) + offset
            if target[target_index] == query[query_index]:
                mapping[220 + target_index] = residues[query_index]
    return mapping, alignment


def closest_contacts(chain, ligand):
    contacts = []
    ligand_atoms = [atom for atom in ligand if atom.element.name not in ['H', 'D']]
    for residue in chain:
        if residue.het_flag != 'A' or not gemmi.find_tabulated_residue(residue.name).is_amino_acid():
            continue
        for protein_atom in residue:
            if protein_atom.element.name in ['H', 'D']:
                continue
            protein_position = atom_position(protein_atom)
            for ligand_atom in ligand_atoms:
                distance = float(np.linalg.norm(protein_position - atom_position(ligand_atom)))
                polar = protein_atom.element.name in ['N', 'O'] and ligand_atom.element.name in ['N', 'O']
                carbon = protein_atom.element.name == 'C' and ligand_atom.element.name == 'C'
                if (polar and distance <= 3.6) or (carbon and distance <= 4.2):
                    contacts.append({
                        'residue': f'{residue.name}{residue.seqid.num}',
                        'protein_atom': protein_atom.name,
                        'ligand_atom': ligand_atom.name,
                        'distance_A': distance,
                        'type': 'polar_contact' if polar else 'carbon_contact',
                    })
    return sorted(contacts, key=lambda row: row['distance_A'])


def ligand_identity():
    block = gemmi.cif.read(str(PDB / 'STI.cif')).sole_block()
    atom_table = block.find(['_chem_comp_atom.atom_id', '_chem_comp_atom.type_symbol', '_chem_comp_atom.charge', '_chem_comp_atom.pdbx_aromatic_flag'])
    bond_table = block.find(['_chem_comp_bond.atom_id_1', '_chem_comp_bond.atom_id_2', '_chem_comp_bond.value_order'])
    atom_index = {}
    molecule = Chem.RWMol()
    for row in atom_table:
        atom_id, element, charge, aromatic = row
        atom = Chem.Atom(element)
        atom.SetFormalCharge(int(charge))
        atom.SetNoImplicit(True)
        atom.SetIsAromatic(aromatic == 'Y')
        atom_index[atom_id] = molecule.AddAtom(atom)
    order_map = {'SING': Chem.BondType.SINGLE, 'DOUB': Chem.BondType.DOUBLE, 'TRIP': Chem.BondType.TRIPLE, 'AROM': Chem.BondType.AROMATIC}
    for row in bond_table:
        atom_1, atom_2, order = row
        molecule.AddBond(atom_index[atom_1], atom_index[atom_2], order_map[order])
    mol = molecule.GetMol()
    Chem.SanitizeMol(mol)
    return {
        'pdb_component': 'STI',
        'name': block.find_value('_chem_comp.name'),
        'synonyms': block.find_value('_chem_comp.pdbx_synonyms'),
        'formula_record': block.find_value('_chem_comp.formula'),
        'formula_rdkit': rdMolDescriptors.CalcMolFormula(mol),
        'canonical_smiles_rdkit': Chem.MolToSmiles(mol, canonical=True),
        'atom_count': mol.GetNumAtoms(),
        'bond_count': mol.GetNumBonds(),
    }


def analyze_entry(entry_id, ligand_name, abl_sequence):
    structure = gemmi.read_structure(str(PDB / f'{entry_id}.cif'))
    rows = []
    contact_rows = []
    for chain in structure[0]:
        ligands = [residue for residue in chain if residue.name == ligand_name]
        if not ligands:
            continue
        mapping, alignment = map_residues(chain, abl_sequence)
        ligand = ligands[0]
        ligand_center = residue_centroid(ligand)
        row = {
            'pdb_id': entry_id,
            'chain': chain.name,
            'ligand': ligand_name,
            'mapped_key_residues': sum(position in mapping for position in KEY_RESIDUES),
            'ligand_heavy_atoms': sum(atom.element.name not in ['H', 'D'] for atom in ligand),
        }
        for position in KEY_RESIDUES:
            row[f'residue_{position}_pdb'] = mapping[position].seqid.num if position in mapping else None
        if 318 in mapping:
            met318 = mapping[318]
            distances = [
                (float(np.linalg.norm(atom_position(atom) - atom_position(met318.find_atom('N', '*')))), atom.name)
                for atom in ligand if atom.element.name in ['N', 'O']
            ]
            row['hinge_Met318_N_min_ligand_polar_A'], row['hinge_Met318_N_ligand_atom'] = min(distances)
        if 315 in mapping:
            thr315 = mapping[315]
            distances = [
                float(np.linalg.norm(atom_position(atom) - atom_position(thr315.find_atom('OG1', '*'))))
                for atom in ligand if atom.element.name in ['N', 'O']
            ]
            row['gatekeeper_Thr315_OG1_min_ligand_polar_A'] = min(distances)
        if 382 in mapping:
            phe382 = mapping[382]
            phe_center = residue_centroid(phe382, ['CG', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ'])
            row['DFG_Phe382_ring_to_ligand_centroid_A'] = float(np.linalg.norm(phe_center - ligand_center))
        if 381 in mapping and 286 in mapping:
            asp381 = mapping[381]
            glu286 = mapping[286]
            asp_center = residue_centroid(asp381, ['OD1', 'OD2'])
            glu_center = residue_centroid(glu286, ['OE1', 'OE2'])
            row['DFG_Asp381_to_alphaC_Glu286_A'] = float(np.linalg.norm(asp_center - glu_center))
        if 381 in mapping and 271 in mapping:
            asp381 = mapping[381]
            lys271 = mapping[271]
            asp_center = residue_centroid(asp381, ['OD1', 'OD2'])
            row['DFG_Asp381_to_Lys271_NZ_A'] = float(np.linalg.norm(asp_center - atom_position(lys271.find_atom('NZ', '*'))))
        rows.append(row)
        for contact in closest_contacts(chain, ligand):
            contact_rows.append({'pdb_id': entry_id, 'chain': chain.name, **contact})
    return rows, contact_rows


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    fasta = (PDB / 'ABL1_P00519.fasta').read_text().splitlines()
    abl_sequence = ''.join(fasta[1:]).upper()
    identity = ligand_identity()
    (OUT / 'ligand_identity.json').write_text(json.dumps(identity, indent=2))
    print('ligand', identity, flush=True)
    all_rows = []
    all_contacts = []
    for entry_id, ligand_name in [('1IEP', 'STI'), ('1OPJ', 'STI'), ('2HYY', 'STI'), ('2G2I', 'ADP'), ('2GQG', '1N1')]:
        rows, contacts = analyze_entry(entry_id, ligand_name, abl_sequence)
        all_rows.extend(rows)
        all_contacts.extend(contacts)
        for row in rows:
            print(row, flush=True)
    pd.DataFrame(all_rows).to_csv(OUT / 'geometry.csv', index=False)
    pd.DataFrame(all_contacts).to_csv(OUT / 'contacts.csv', index=False)
    (OUT / 'geometry.json').write_text(json.dumps(all_rows, indent=2))


if __name__ == '__main__':
    main()
