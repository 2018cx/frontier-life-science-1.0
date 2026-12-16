#!/usr/bin/env python3
"""Compare the BIKE-baricitinib co-crystal with experimental AAK1 structures.

This is a structural-compatibility analysis.  It does not turn ligand transfer
into a measured AAK1 affinity.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

ROOT = Path('/app/analysis')
OUT = ROOT / 'tables'
parser = PDBParser(QUIET=True)


def chain_residues(structure, chain_id):
    chain = structure[0][chain_id]
    return [r for r in chain if r.id[0] == ' ']


def sequence(residues):
    return ''.join(seq1(r.resname) for r in residues)


def align_map(seq_a, seq_b):
    aligner = PairwiseAligner()
    aligner.mode = 'global'
    aligner.substitution_matrix = substitution_matrices.load('BLOSUM62')
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    alignment = aligner.align(seq_a, seq_b)[0]
    mapping = {}
    for (a0, a1), (b0, b1) in zip(*alignment.aligned):
        for offset in range(a1 - a0):
            mapping[a0 + offset] = b0 + offset
    return alignment, mapping


def kabsch(mobile, target):
    """Return rotation/translation mapping mobile row vectors onto target."""
    mobile = np.asarray(mobile, dtype=float)
    target = np.asarray(target, dtype=float)
    c_mobile = mobile.mean(axis=0)
    c_target = target.mean(axis=0)
    x = mobile - c_mobile
    y = target - c_target
    h = x.T @ y
    u, _, vt = np.linalg.svd(h)
    rotation = u @ vt
    if np.linalg.det(rotation) < 0:
        u[:, -1] *= -1
        rotation = u @ vt
    translation = c_target - c_mobile @ rotation
    fitted = mobile @ rotation + translation
    rmsd = math.sqrt(np.mean(np.sum((fitted - target) ** 2, axis=1)))
    return rotation, translation, rmsd


def heavy_atoms(residue):
    return [a for a in residue if a.element != 'H']


def min_distance(coords_a, coords_b):
    delta = coords_a[:, None, :] - coords_b[None, :, :]
    return np.sqrt(np.sum(delta ** 2, axis=2))


def residue_coords(residue, atom_name='CA'):
    if atom_name not in residue:
        return None
    return residue[atom_name].coord.astype(float)


def main():
    bike = parser.get_structure('4W9X', ROOT / 'raw/structure/4W9X.pdb')
    bike_res = chain_residues(bike, 'A')
    bike_seq = sequence(bike_res)
    ligand = next(r for r in bike[0]['A'] if r.resname == '3JW')
    ligand_coords = np.array([a.coord for a in heavy_atoms(ligand)], dtype=float)
    ligand_atoms = [a for a in heavy_atoms(ligand)]

    # Contacts in the experimentally observed BIKE complex.
    contact_rows = []
    for residue in bike_res:
        atoms = heavy_atoms(residue)
        if not atoms:
            continue
        d = min_distance(ligand_coords, np.array([a.coord for a in atoms], dtype=float))
        minimum = float(d.min())
        if minimum <= 5.0:
            atom_i, atom_j = np.unravel_index(np.argmin(d), d.shape)
            contact_rows.append({
                'bike_residue': residue.resname,
                'bike_resseq': int(residue.id[1]),
                'bike_atom': atoms[atom_j].name,
                'ligand_atom': ligand_atoms[atom_i].name,
                'min_distance_A': minimum,
            })

    results = {
        'baricitinib_co_crystal': {
            'entry': '4W9X',
            'protein': 'BMP2K/BIKE',
            'resolution_A': 2.14,
            'ligand_heavy_atoms': len(ligand_atoms),
            'ligand_contacts_within_4A': sum(r['min_distance_A'] <= 4.0 for r in contact_rows),
            'ligand_contacts_within_5A': len(contact_rows),
        },
        'aak1_structures': [],
    }

    structures = [
        ('4WSQ', 'A', 'KSA'),
        ('4WSQ', 'B', 'KSA'),
        ('5L4Q', 'A', 'LKB'),
        ('5L4Q', 'B', 'LKB'),
        ('5TE0', 'A', 'XIN'),
    ]
    all_contact_maps = []
    for pdb_id, chain_id, ligand_name in structures:
        structure = parser.get_structure(pdb_id, ROOT / f'raw/structure/{pdb_id}.pdb')
        aak_res = chain_residues(structure, chain_id)
        aak_seq = sequence(aak_res)
        alignment, mapping = align_map(bike_seq, aak_seq)
        aligned = [(i, mapping[i]) for i in range(len(bike_seq)) if i in mapping]
        identical = sum(bike_seq[i] == aak_seq[j] for i, j in aligned)
        positive = sum(
            substitution_matrices.load('BLOSUM62')[bike_seq[i], aak_seq[j]] > 0
            for i, j in aligned
        )
        pairs = []
        for i, j in aligned:
            ca_b = residue_coords(bike_res[i])
            ca_a = residue_coords(aak_res[j])
            if ca_b is not None and ca_a is not None:
                pairs.append((i, j, ca_b, ca_a))
        mobile = np.array([p[2] for p in pairs])
        target = np.array([p[3] for p in pairs])
        rotation, translation, rmsd = kabsch(mobile, target)
        transferred = ligand_coords @ rotation + translation

        aak_heavy = []
        aak_heavy_residues = []
        for residue in aak_res:
            for atom in heavy_atoms(residue):
                aak_heavy.append(atom.coord)
                aak_heavy_residues.append((residue, atom))
        aak_heavy = np.array(aak_heavy, dtype=float)
        distances = min_distance(transferred, aak_heavy)
        min_d = float(distances.min())
        clashes_1_5 = int((distances < 1.5).sum())
        clashes_2_0 = int((distances < 2.0).sum())
        contacts_4 = int((distances < 4.0).sum())

        # Pocket CA RMSD for BIKE residues within 5 A of baricitinib.
        pocket_pairs = []
        pocket_contact_residues = []
        for row in contact_rows:
            i = next(k for k, r in enumerate(bike_res) if r.id[1] == row['bike_resseq'])
            if i not in mapping:
                continue
            j = mapping[i]
            mapped = aak_res[j]
            pocket_contact_residues.append({
                **row,
                'aak1_residue': mapped.resname,
                'aak1_resseq': int(mapped.id[1]),
                'identical': seq1(bike_res[i].resname) == seq1(mapped.resname),
                'blosum62': int(substitution_matrices.load('BLOSUM62')[seq1(bike_res[i].resname), seq1(mapped.resname)]),
            })
            ca_b = residue_coords(bike_res[i])
            ca_a = residue_coords(mapped)
            if ca_b is not None and ca_a is not None:
                pocket_pairs.append((ca_b, ca_a))
        pocket_rmsd = None
        if pocket_pairs:
            pocket_b = np.array([p[0] for p in pocket_pairs])
            pocket_a = np.array([p[1] for p in pocket_pairs])
            fitted = pocket_b @ rotation + translation
            pocket_rmsd = math.sqrt(np.mean(np.sum((fitted - pocket_a) ** 2, axis=1)))

        within4 = [r for r in pocket_contact_residues if r['min_distance_A'] <= 4.0]
        within5 = pocket_contact_residues
        result = {
            'entry': pdb_id,
            'chain': chain_id,
            'co_crystal_ligand': ligand_name,
            'aligned_residue_pairs': len(aligned),
            'sequence_identity_aligned': identical / len(aligned),
            'sequence_positive_blosum62': positive / len(aligned),
            'ca_pairs': len(pairs),
            'ca_rmsd_A': rmsd,
            'pocket_ca_rmsd_A': pocket_rmsd,
            'bike_contact_residues_within_4A': len(within4),
            'aak1_identical_contacts_within_4A': sum(r['identical'] for r in within4),
            'bike_contact_residues_within_5A': len(within5),
            'aak1_identical_contacts_within_5A': sum(r['identical'] for r in within5),
            'aak1_positive_blosum_contacts_within_5A': sum(r['blosum62'] > 0 for r in within5),
            'transferred_ligand_min_distance_A': min_d,
            'transferred_ligand_atom_pairs_below_1_5A': clashes_1_5,
            'transferred_ligand_atom_pairs_below_2_0A': clashes_2_0,
            'transferred_ligand_atom_pairs_below_4_0A': contacts_4,
            'contact_map': pocket_contact_residues,
        }
        results['aak1_structures'].append(result)
        all_contact_maps.extend(pocket_contact_residues)

    OUT.mkdir(exist_ok=True)
    (OUT / 'structure_compatibility.json').write_text(json.dumps(results, indent=2))
    with (OUT / 'bike_baricitinib_contact_map.tsv').open('w') as handle:
        keys = ['bike_residue','bike_resseq','bike_atom','ligand_atom','min_distance_A']
        handle.write('\t'.join(keys) + '\n')
        for row in contact_rows:
            handle.write('\t'.join(str(row[k]) for k in keys) + '\n')
    print(json.dumps({
        'baricitinib_co_crystal': results['baricitinib_co_crystal'],
        'aak1_summary': [{k: v for k, v in r.items() if k != 'contact_map'} for r in results['aak1_structures']],
    }, indent=2))


if __name__ == '__main__':
    main()
