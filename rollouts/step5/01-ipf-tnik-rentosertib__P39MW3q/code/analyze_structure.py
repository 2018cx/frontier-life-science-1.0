#!/usr/bin/env python3
import csv
import json
from collections import defaultdict
from pathlib import Path

import gemmi
import numpy as np
from Bio import Align
from Bio.Align import substitution_matrices

RAW = Path('/app/analysis/raw')
OUT = Path('/app/analysis/results')
OUT.mkdir(parents=True, exist_ok=True)

uniprot_lines = (RAW / 'uniprot_tnik.tsv').read_text().splitlines()
header = uniprot_lines[0].split('\t')
record = dict(zip(header, uniprot_lines[1].split('\t')))
canonical = record['Sequence']
assert record['Entry'] == 'Q9UKE5'


def residue_one_letter(residue):
    info = gemmi.find_tabulated_residue(residue.name)
    code = info.one_letter_code.upper()
    return code if code in 'ACDEFGHIKLMNPQRSTVWY' else 'X'


def polymer_data(chain):
    residues = list(chain.get_polymer())
    sequence = ''.join(residue_one_letter(r) for r in residues)
    aligner = Align.PairwiseAligner()
    aligner.mode = 'global'
    aligner.substitution_matrix = substitution_matrices.load('BLOSUM62')
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    alignment = aligner.align(canonical, sequence)[0]
    mapping = {}
    for (canonical_start, canonical_end), (pdb_start, pdb_end) in zip(*alignment.aligned):
        for offset in range(pdb_end - pdb_start):
            mapping[int(pdb_start + offset)] = int(canonical_start + offset + 1)
    return residues, sequence, mapping, alignment


def atom_coordinates(residue):
    return [(atom, np.array([atom.pos.x, atom.pos.y, atom.pos.z], dtype=float)) for atom in residue]


def fit_transform(moving, fixed):
    moving = np.asarray(moving, dtype=float)
    fixed = np.asarray(fixed, dtype=float)
    moving_center = moving.mean(axis=0)
    fixed_center = fixed.mean(axis=0)
    moving_zero = moving - moving_center
    fixed_zero = fixed - fixed_center
    u, _, vt = np.linalg.svd(moving_zero.T @ fixed_zero)
    correction = np.eye(3)
    correction[-1, -1] = np.linalg.det(u @ vt)
    rotation = u @ correction @ vt
    return moving_zero @ rotation + fixed_center, moving_center, fixed_center, rotation


def rmsd(moving, fixed):
    transformed, _, _, _ = fit_transform(moving, fixed)
    return float(np.sqrt(np.mean(np.sum((transformed - fixed) ** 2, axis=1))))


structure = gemmi.read_structure(str(RAW / '8ZML.CIF'))
apo = gemmi.read_structure(str(RAW / '8X88.CIF'))
entity = next(e for e in structure.entities if e.entity_type == gemmi.EntityType.Polymer)
construct_sequence = ''.join(residue_one_letter(type('R', (), {'name': name})()) for name in entity.full_sequence)
canonical_start = canonical.find(construct_sequence)
assert canonical_start >= 0, 'Construct is not an exact canonical TNIK subsequence'

chain_results = []
chain_data = {}
for chain in structure[0]:
    ligand_residues = [r for r in chain if r.name == 'A1D8H']
    if not ligand_residues:
        continue
    assert len(ligand_residues) == 1
    ligand = ligand_residues[0]
    residues, sequence, mapping, alignment = polymer_data(chain)
    chain_data[chain.name] = (residues, mapping)
    protein_atoms = []
    for index, residue in enumerate(residues):
        for atom, xyz in atom_coordinates(residue):
            protein_atoms.append((index, residue, atom, xyz))

    ligand_atoms = atom_coordinates(ligand)
    contacts = []
    minimum_by_residue = {}
    element_pairs = defaultdict(int)
    for ligand_atom, ligand_xyz in ligand_atoms:
        for index, residue, protein_atom, protein_xyz in protein_atoms:
            distance = float(np.linalg.norm(ligand_xyz - protein_xyz))
            key = (index, residue.seqid.num)
            if key not in minimum_by_residue or distance < minimum_by_residue[key]['distance_A']:
                minimum_by_residue[key] = {
                    'pdb_residue': residue.seqid.num,
                    'residue': residue.name,
                    'canonical_residue': mapping.get(index),
                    'ligand_atom': ligand_atom.name,
                    'protein_atom': protein_atom.name,
                    'distance_A': distance,
                }
            if distance <= 4.0:
                contacts.append({
                    'ligand_atom': ligand_atom.name,
                    'ligand_element': ligand_atom.element.name,
                    'protein_atom': protein_atom.name,
                    'protein_element': protein_atom.element.name,
                    'pdb_residue': residue.seqid.num,
                    'residue': residue.name,
                    'canonical_residue': mapping.get(index),
                    'distance_A': distance,
                })
                element_pairs[f'{ligand_atom.element.name}-{protein_atom.element.name}'] += 1

    b_factors = [float(atom.b_iso) for atom, _ in ligand_atoms]
    occupancies = [float(atom.occ) for atom, _ in ligand_atoms]
    minimum_distances = sorted(minimum_by_residue.values(), key=lambda x: x['distance_A'])
    chain_results.append({
        'chain': chain.name,
        'ligand_residue': ligand.name,
        'ligand_atom_count': len(ligand_atoms),
        'ligand_formula_from_cif': 'C27 H30 F N7 O',
        'ligand_occupancies': sorted(set(occupancies)),
        'ligand_mean_B_A2': float(np.mean(b_factors)),
        'ligand_B_range_A2': [float(np.min(b_factors)), float(np.max(b_factors))],
        'protein_residues_within_4A': len({c['pdb_residue'] for c in contacts}),
        'protein_atom_contacts_within_4A': len(contacts),
        'contacts_within_3_5A': sum(c['distance_A'] <= 3.5 for c in contacts),
        'contacts_within_3A': sum(c['distance_A'] <= 3.0 for c in contacts),
        'element_pair_contact_counts_within_4A': dict(element_pairs),
        'closest_residues': minimum_distances[:20],
        'contacts': sorted(contacts, key=lambda x: x['distance_A']),
    })


def ca_map(chain, mapping):
    residues, _ = chain_data[chain] if chain in chain_data else (None, None)
    if residues is None:
        residues, _, mapping, _ = polymer_data(chain)
    result = {}
    for index, residue in enumerate(residues):
        ca = residue.find_atom('CA', '*')
        canonical_number = mapping.get(index)
        if ca is not None and canonical_number is not None:
            result[canonical_number] = np.array([ca.pos.x, ca.pos.y, ca.pos.z])
    return result


complex_chain = structure[0]['A']
complex_residues, complex_mapping = chain_data['A']
complex_ca = ca_map('A', complex_mapping)
apo_residues, _, apo_mapping, _ = polymer_data(apo[0]['A'])
apo_ca = {}
for index, residue in enumerate(apo_residues):
    ca = residue.find_atom('CA', '*')
    canonical_number = apo_mapping.get(index)
    if ca is not None and canonical_number is not None:
        apo_ca[canonical_number] = np.array([ca.pos.x, ca.pos.y, ca.pos.z])

ligand = next(r for r in complex_chain if r.name == 'A1D8H')
ligand_xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in ligand])
pocket_canonical = set()
for index, residue in enumerate(complex_residues):
    canonical_number = complex_mapping.get(index)
    if canonical_number is None:
        continue
    for atom in residue:
        xyz = np.array([atom.pos.x, atom.pos.y, atom.pos.z])
        if np.min(np.linalg.norm(ligand_xyz - xyz, axis=1)) <= 6.0:
            pocket_canonical.add(canonical_number)
            break
common_pocket = sorted(pocket_canonical & set(apo_ca))
common_all = sorted(set(complex_ca) & set(apo_ca))

complex_b_ca = ca_map('B', chain_data['B'][1])
common_ab = sorted(set(complex_ca) & set(complex_b_ca))
moving_xyz = np.array([complex_b_ca[n] for n in common_ab])
fixed_xyz = np.array([complex_ca[n] for n in common_ab])
_, moving_center, fixed_center, rotation = fit_transform(moving_xyz, fixed_xyz)
ligand_a = next(r for r in structure[0]['A'] if r.name == 'A1D8H')
ligand_b = next(r for r in structure[0]['B'] if r.name == 'A1D8H')
atom_names_a = [a.name for a in ligand_a]
ligand_a_xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in ligand_a])
ligand_b_by_name = {a.name: np.array([a.pos.x, a.pos.y, a.pos.z]) for a in ligand_b}
ligand_b_xyz = np.array([ligand_b_by_name[name] for name in atom_names_a])
ligand_b_fitted = (ligand_b_xyz - moving_center) @ rotation + fixed_center
ligand_pose_rmsd = float(np.sqrt(np.mean(np.sum((ligand_b_fitted - ligand_a_xyz) ** 2, axis=1))))

summary = {
    'pdb_entry': '8ZML',
    'method': 'X-ray diffraction',
    'resolution_A': 2.489,
    'protein': 'Homo sapiens TNIK',
    'canonical_uniprot': record['Entry'],
    'canonical_length_aa': len(canonical),
    'construct_length_aa': len(construct_sequence),
    'construct_canonical_start_1based': canonical_start + 1,
    'construct_canonical_end_1based': canonical_start + len(construct_sequence),
    'construct_identity_to_canonical': 1.0,
    'construct_coverage_of_canonical': len(construct_sequence) / len(canonical),
    'chains': chain_results,
    'apo_entry': '8X88',
    'apo_resolution_A': 2.7,
    'pocket_CA_residues_compared': len(common_pocket),
    'pocket_CA_RMSD_complex_to_apo_A': rmsd([complex_ca[n] for n in common_pocket], [apo_ca[n] for n in common_pocket]),
    'all_common_CA_residues_compared': len(common_all),
    'all_common_CA_RMSD_complex_to_apo_A': rmsd([complex_ca[n] for n in common_all], [apo_ca[n] for n in common_all]),
    'interchain_protein_fitted_ligand_pose_RMSD_A': ligand_pose_rmsd,
}

with (OUT / 'structure_analysis.json').open('w') as handle:
    json.dump(summary, handle, indent=2)

contact_rows = []
for chain in chain_results:
    for contact in chain['contacts']:
        contact_rows.append({'chain': chain['chain'], **contact})
with (OUT / 'rentosertib_contacts.tsv').open('w', newline='') as handle:
    writer = csv.DictWriter(handle, fieldnames=list(contact_rows[0]), delimiter='\t')
    writer.writeheader()
    writer.writerows(contact_rows)

print(json.dumps({k: v for k, v in summary.items() if k != 'chains'}, indent=2))
for chain in chain_results:
    print(json.dumps({k: v for k, v in chain.items() if k not in ('contacts', 'closest_residues')}, indent=2))
    print('Closest residues:')
    for residue in chain['closest_residues'][:15]:
        print(residue)
