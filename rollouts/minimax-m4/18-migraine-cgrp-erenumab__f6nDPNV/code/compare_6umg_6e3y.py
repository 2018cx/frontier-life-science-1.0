#!/usr/bin/env python3
"""Align the 6UMG receptor ECD to active CGRP-bound receptor 6E3Y.

This is an alignment-based mechanistic comparison, not an experimental ternary
structure.  It asks whether the crystallographically observed erenumab epitope
overlaps the CGRP-contacting surface and whether placing the Fab into the active
receptor frame creates a steric clash with CGRP.
"""
import copy
import csv
import math
import os

import numpy as np
from Bio.PDB import PDBParser, Superimposer
from scipy.spatial.distance import cdist

ROOT = "/app/analysis"
OUT = f"{ROOT}/results"
os.makedirs(OUT, exist_ok=True)

parser = PDBParser(QUIET=True)
umg = parser.get_structure("6UMG", f"{ROOT}/structures/6UMG.pdb")[0]
ACTIVE_STRUCTURES = {
    "6E3Y": parser.get_structure("6E3Y", f"{ROOT}/structures/6E3Y.pdb")[0],
    "7KNU": parser.get_structure("7KNU", f"{ROOT}/structures/7KNU.pdb")[0],
}


def protein_atoms(chain):
    for residue in chain:
        if residue.id[0] != " ":
            continue
        # 6UMG CALCRL author residues 21-22 are expression-tag sequence.
        if chain.id in {"C", "c"} and residue.id[1] < 23:
            continue
        if chain.id in {"R", "r"} and residue.id[1] < 26:
            continue
        for atom in residue:
            if atom.element != "H":
                yield residue, atom


def label(residue):
    return f"{residue.resname}{residue.id[1]}{residue.id[2].strip()}"


def paired_ca(chain_a, chain_b):
    residues_a = {r.id[1]: r for r in chain_a if r.id[0] == " " and "CA" in r}
    residues_b = {r.id[1]: r for r in chain_b if r.id[0] == " " and "CA" in r}
    numbers = sorted(set(residues_a) & set(residues_b))
    return numbers, [residues_a[n]["CA"] for n in numbers], [residues_b[n]["CA"] for n in numbers]


def contacts(chains_a, chains_b, cutoff):
    atoms_a = [(chain.id, residue, atom) for chain in chains_a for residue, atom in protein_atoms(chain)]
    atoms_b = [(chain.id, residue, atom) for chain in chains_b for residue, atom in protein_atoms(chain)]
    distances = cdist(
        np.array([atom.coord for _, _, atom in atoms_a]),
        np.array([atom.coord for _, _, atom in atoms_b]),
    )
    rows, cols = np.where(distances <= cutoff)
    return [
        (*atoms_a[row], *atoms_b[col], float(distances[row, col]))
        for row, col in zip(rows, cols)
    ]


summary = []
overlap_rows = []
for active_name, active in ACTIVE_STRUCTURES.items():
    # CGRP contacts observed in the active receptor structure.
    cgrp_contacts = contacts([active["P"]], [active["R"], active["E"]], 4.0)
    cgrp_calcrl = {row[4].id[1] for row in cgrp_contacts if row[3] == "R"}
    cgrp_ramp1 = {row[4].id[1] for row in cgrp_contacts if row[3] == "E"}

    for copy_name, antibody_ids, calcrl_id, ramp1_id in [
        ("copy1", ["H", "L"], "C", "R"),
        ("copy2", ["h", "l"], "c", "r"),
    ]:
        moving = copy.deepcopy(umg)
        moving_model = moving
        cal_n, active_cal_atoms, moving_cal_atoms = paired_ca(active["R"], moving_model[calcrl_id])
        ramp_n, active_ramp_atoms, moving_ramp_atoms = paired_ca(active["E"], moving_model[ramp1_id])

        superimposer = Superimposer()
        superimposer.set_atoms(
            active_cal_atoms + active_ramp_atoms,
            moving_cal_atoms + moving_ramp_atoms,
        )
        rmsd = float(superimposer.rms)
        atoms_to_transform = [
            atom
            for chain_id in antibody_ids + [calcrl_id, ramp1_id]
            for atom in moving_model[chain_id].get_atoms()
        ]
        superimposer.apply(atoms_to_transform)

        # Observed erenumab contacts, mapped by UniProt/author residue number.
        fab_contacts = contacts([moving_model[c] for c in antibody_ids], [moving_model[calcrl_id], moving_model[ramp1_id]], 4.0)
        fab_calcrl = {row[4].id[1] for row in fab_contacts if row[3] == calcrl_id}
        fab_ramp1 = {row[4].id[1] for row in fab_contacts if row[3] == ramp1_id}

        # Place the transformed Fab into the active CGRP-bound receptor frame.
        clash_contacts = contacts([moving_model[c] for c in antibody_ids], [active["P"]], 4.0)
        atom_coords_fab = np.array([atom.coord for c in antibody_ids for _, atom in protein_atoms(moving_model[c])])
        atom_coords_cgrp = np.array([atom.coord for _, atom in protein_atoms(active["P"])])
        all_distances = cdist(atom_coords_fab, atom_coords_cgrp)

        for residue_number in sorted(fab_calcrl | cgrp_calcrl):
            overlap_rows.append(
                {
                    "active_structure": active_name,
                    "copy": copy_name,
                    "receptor": "CALCRL",
                    "residue_number": residue_number,
                    "erenumab_contact": residue_number in fab_calcrl,
                    "CGRP_contact": residue_number in cgrp_calcrl,
                }
            )
        for residue_number in sorted(fab_ramp1 | cgrp_ramp1):
            overlap_rows.append(
                {
                    "active_structure": active_name,
                    "copy": copy_name,
                    "receptor": "RAMP1",
                    "residue_number": residue_number,
                    "erenumab_contact": residue_number in fab_ramp1,
                    "CGRP_contact": residue_number in cgrp_ramp1,
                }
            )

        summary.append(
            {
                "active_structure": active_name,
                "copy": copy_name,
                "aligned_CA_CALCRL": len(cal_n),
                "aligned_CA_RAMP1": len(ramp_n),
                "alignment_RMSD_A": rmsd,
                "erenumab_CALCRL_contact_residues": len(fab_calcrl),
                "CGRP_CALCRL_contact_residues": len(cgrp_calcrl),
                "overlap_CALCRL_residues": len(fab_calcrl & cgrp_calcrl),
                "erenumab_RAMP1_contact_residues": len(fab_ramp1),
                "CGRP_RAMP1_contact_residues": len(cgrp_ramp1),
                "overlap_RAMP1_residues": len(fab_ramp1 & cgrp_ramp1),
                "Fab_CGRP_min_distance_A_after_alignment": float(all_distances.min()),
                "Fab_CGRP_atom_pairs_lt_2A": int((all_distances < 2.0).sum()),
                "Fab_CGRP_atom_pairs_lt_3A": int((all_distances < 3.0).sum()),
                "Fab_CGRP_atom_pairs_lt_4A": int((all_distances < 4.0).sum()),
                "Fab_CGRP_residue_pairs_lt_4A": len({(label(row[1]), label(row[4])) for row in clash_contacts}),
            }
        )


with open(f"{OUT}/6UMG_vs_active_CGRP_summary.tsv", "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(summary[0].keys()), delimiter="\t")
    writer.writeheader()
    writer.writerows(summary)
with open(f"{OUT}/6UMG_vs_active_CGRP_epitope_overlap.tsv", "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(overlap_rows[0].keys()), delimiter="\t")
    writer.writeheader()
    writer.writerows(overlap_rows)

for row in summary:
    print(row)
