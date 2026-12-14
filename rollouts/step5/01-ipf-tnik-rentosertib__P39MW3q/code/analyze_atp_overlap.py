#!/usr/bin/env python3
import json
from pathlib import Path

import gemmi
import numpy as np
from Bio import Align
from Bio.Align import substitution_matrices


RAW = Path('/app/analysis/raw')
OUT = Path('/app/analysis/results')

uniprot_lines = (RAW / 'uniprot_tnik.tsv').read_text().splitlines()
header = uniprot_lines[0].split('\t')
record = dict(zip(header, uniprot_lines[1].split('\t')))
canonical = record['Sequence']


def residue_one_letter(residue):
    code = gemmi.find_tabulated_residue(residue.name).one_letter_code.upper()
    return code if code in 'ACDEFGHIKLMNPQRSTVWY' else 'X'


def polymer_data(chain):
    residues = list(chain.get_polymer())
    sequence = ''.join(residue_one_letter(residue) for residue in residues)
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
    return residues, sequence, mapping


def ca_map(chain):
    residues, _, mapping = polymer_data(chain)
    result = {}
    for index, residue in enumerate(residues):
        ca = residue.find_atom('CA', '*')
        canonical_number = mapping.get(index)
        if ca is not None and canonical_number is not None:
            result[canonical_number] = np.array([ca.pos.x, ca.pos.y, ca.pos.z])
    return residues, mapping, result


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


def heavy_atoms(residue):
    return [
        (atom.name, atom.element.name, np.array([atom.pos.x, atom.pos.y, atom.pos.z]))
        for atom in residue
        if atom.element.name not in {'H', 'D'}
    ]


def residue_by_name(chain, name):
    matches = [residue for residue in chain if residue.name == name]
    if len(matches) != 1:
        raise ValueError((chain.name, name, len(matches)))
    return matches[0]


complex_structure = gemmi.read_structure(str(RAW / '8ZML.CIF'))
atp_structure = gemmi.read_structure(str(RAW / '7XZR.CIF'))
results = []

for chain_name in ['A', 'B']:
    complex_chain = complex_structure[0][chain_name]
    atp_chain = atp_structure[0][chain_name]
    complex_residues, complex_mapping, complex_ca = ca_map(complex_chain)
    atp_residues, atp_mapping, atp_ca = ca_map(atp_chain)
    common = sorted(set(complex_ca) & set(atp_ca))
    moving = np.array([atp_ca[number] for number in common])
    fixed = np.array([complex_ca[number] for number in common])
    fitted, moving_center, fixed_center, rotation = fit_transform(moving, fixed)
    protein_rmsd = float(np.sqrt(np.mean(np.sum((fitted - fixed) ** 2, axis=1))))

    def transform(xyz):
        return (xyz - moving_center) @ rotation + fixed_center

    rentosertib = heavy_atoms(residue_by_name(complex_chain, 'A1D8H'))
    anp = [(name, element, transform(xyz)) for name, element, xyz in heavy_atoms(residue_by_name(atp_chain, 'ANP'))]
    rentosertib_xyz = np.array([xyz for _, _, xyz in rentosertib])
    anp_xyz = np.array([xyz for _, _, xyz in anp])
    distances = np.linalg.norm(rentosertib_xyz[:, None, :] - anp_xyz[None, :, :], axis=2)

    protein_atoms = []
    for index, residue in enumerate(complex_residues):
        canonical_number = complex_mapping.get(index)
        if canonical_number is None:
            continue
        atoms = [(atom, np.array([atom.pos.x, atom.pos.y, atom.pos.z])) for atom in residue]
        for atom, xyz in atoms:
            protein_atoms.append((canonical_number, atom, xyz))

    def contact_residues(ligand_xyz, cutoff):
        result = set()
        for canonical_number, _, protein_xyz in protein_atoms:
            if np.min(np.linalg.norm(ligand_xyz - protein_xyz, axis=1)) <= cutoff:
                result.add(canonical_number)
        return result

    rentosertib_contacts = contact_residues(rentosertib_xyz, 4.0)
    anp_contacts = contact_residues(anp_xyz, 4.0)
    contact_union = rentosertib_contacts | anp_contacts
    contact_intersection = rentosertib_contacts & anp_contacts
    contact_jaccard = len(contact_intersection) / len(contact_union)

    complex_mg = residue_by_name(complex_chain, 'MG')
    atp_mg = residue_by_name(atp_chain, 'MG')
    complex_mg_xyz = np.array([complex_mg[0].pos.x, complex_mg[0].pos.y, complex_mg[0].pos.z])
    atp_mg_xyz = transform(np.array([atp_mg[0].pos.x, atp_mg[0].pos.y, atp_mg[0].pos.z]))

    results.append({
        'chain': chain_name,
        'atp_reference_entry': '7XZR',
        'atp_reference_ligand': 'ANP',
        'protein_common_CA_count': len(common),
        'protein_CA_RMSD_A': protein_rmsd,
        'rentosertib_heavy_atom_count': len(rentosertib),
        'ANP_heavy_atom_count': len(anp),
        'ligand_centroid_distance_A': float(np.linalg.norm(rentosertib_xyz.mean(axis=0) - anp_xyz.mean(axis=0))),
        'minimum_interligand_heavy_atom_distance_A': float(distances.min()),
        'interligand_atom_pairs_within_2A': int((distances <= 2.0).sum()),
        'interligand_atom_pairs_within_3A': int((distances <= 3.0).sum()),
        'interligand_atom_pairs_within_4A': int((distances <= 4.0).sum()),
        'rentosertib_contact_residues_4A': sorted(rentosertib_contacts),
        'ANP_contact_residues_4A': sorted(anp_contacts),
        'shared_contact_residues_4A': sorted(contact_intersection),
        'contact_residue_jaccard_4A': contact_jaccard,
        'Mg_distance_after_protein_alignment_A': float(np.linalg.norm(complex_mg_xyz - atp_mg_xyz)),
        'nearest_rentosertib_atom_to_aligned_reference_Mg': {
            'atom': rentosertib[int(np.argmin(np.linalg.norm(rentosertib_xyz - atp_mg_xyz, axis=1)))][0],
            'distance_A': float(np.min(np.linalg.norm(rentosertib_xyz - atp_mg_xyz, axis=1))),
        },
    })

reference_sequence = ''.join(residue_one_letter(residue) for residue in atp_structure[0]['A'].get_polymer())
reference_start = canonical.find(reference_sequence)
if reference_start < 0:
    raise ValueError('7XZR observed construct is not an exact canonical TNIK subsequence')

summary = {
    'complex_entry': '8ZML',
    'ligand': 'A1D8H (Rentosertib)',
    'ATP_analog_reference_entry': '7XZR',
    'ATP_analog': 'ANP',
    'reference_resolution_A': 2.26,
    'reference_construct_length_aa': len(reference_sequence),
    'reference_canonical_start_1based': reference_start + 1,
    'reference_canonical_end_1based': reference_start + len(reference_sequence),
    'reference_construct_identity_to_canonical': 1.0,
    'chains': results,
}
(OUT / 'atp_overlap_analysis.json').write_text(json.dumps(summary, indent=2) + '\n')
print(json.dumps(summary, indent=2))
