#!/usr/bin/env python3
"""Atomic analysis of the erenumab Fab/CGRP-receptor ECD structure 6UMG.

All quantities are calculated from the RCSB coordinates.  The two crystallographic
copies (H/L/C/R and h/l/c/r) are analyzed independently as a reproducibility
control.
"""
import copy
import csv
import math
import os

import numpy as np
import mdtraj as md
from Bio.PDB import PDBParser, Structure, Model, Chain
from scipy.spatial.distance import cdist

ROOT = "/app/analysis"
PDB = f"{ROOT}/structures/6UMG.pdb"
OUT = f"{ROOT}/results"
os.makedirs(OUT, exist_ok=True)

parser = PDBParser(QUIET=True)
structure = parser.get_structure("6UMG", PDB)
model = structure[0]
md_trajectory = md.load_pdb(PDB)

COMPLEXES = {
    "copy1": {"antibody": ["H", "L"], "receptor": ["C", "R"]},
    "copy2": {"antibody": ["h", "l"], "receptor": ["c", "r"]},
}
CHAIN_ROLE = {
    "H": "Fab heavy", "L": "Fab light", "C": "CALCRL ECD", "R": "RAMP1 ECD",
    "h": "Fab heavy", "l": "Fab light", "c": "CALCRL ECD", "r": "RAMP1 ECD",
}


def is_protein_residue(residue):
    return residue.id[0] == " " and residue.resname not in {"HOH", "UNK"}


def is_construct_target_residue(chain_id, residue_number):
    """Exclude modeled expression-tag residues from receptor contacts.

    RCSB maps CALCRL construct positions 29-139 to UniProt Q16602 residues
    23-133.  In the coordinates, CALCRL author residues 21-22 are the final
    two tag residues and are therefore not receptor sequence.  RAMP1 author
    numbering begins at UniProt residue 26, so residues >=26 are target.
    """
    if chain_id in {"C", "c"}:
        return residue_number >= 23
    if chain_id in {"R", "r"}:
        return residue_number >= 26
    return True


def protein_atoms(chain):
    for residue in chain:
        if not is_protein_residue(residue):
            continue
        if not is_construct_target_residue(chain.id, residue.id[1]):
            continue
        for atom in residue:
            if atom.element != "H":
                yield residue, atom


def residue_label(residue):
    return f"{residue.resname}{residue.id[1]}{residue.id[2].strip()}"


def atom_pairs(chains_a, chains_b, cutoff):
    atoms_a = [(chain.id, residue, atom) for chain in chains_a for residue, atom in protein_atoms(chain)]
    atoms_b = [(chain.id, residue, atom) for chain in chains_b for residue, atom in protein_atoms(chain)]
    coords_a = np.array([atom.coord for _, _, atom in atoms_a], dtype=float)
    coords_b = np.array([atom.coord for _, _, atom in atoms_b], dtype=float)
    distances = cdist(coords_a, coords_b)
    rows, cols = np.where(distances <= cutoff)
    return [
        (*atoms_a[row], *atoms_b[col], float(distances[row, col]))
        for row, col in zip(rows, cols)
    ]


def make_subset(chain_ids, name):
    subset = Structure.Structure(name)
    subset_model = Model.Model(0)
    subset.add(subset_model)
    for chain_id in chain_ids:
        source = model[chain_id]
        chain = Chain.Chain(chain_id)
        for residue in source:
            if is_protein_residue(residue):
                chain.add(copy.deepcopy(residue))
        subset_model.add(chain)
    return subset


def sasa(chain_ids, name):
    indices = [
        atom.index
        for atom in md_trajectory.topology.atoms
        if atom.residue.is_protein
        and atom.residue.chain.chain_id in chain_ids
        and is_construct_target_residue(
            atom.residue.chain.chain_id, atom.residue.resSeq
        )
    ]
    subset = md.Trajectory(
        md_trajectory.xyz[:, indices], md_trajectory.topology.subset(indices)
    )
    # MDTraj reports nm^2; convert to Angstrom^2.
    return float(md.shrake_rupley(subset, n_sphere_points=960, mode="atom").sum() * 100.0)


all_contact_rows = []
all_residue_pair_rows = []
summary_rows = []

for copy_name, chains in COMPLEXES.items():
    antibody_ids = chains["antibody"]
    receptor_ids = chains["receptor"]
    antibody_chains = [model[c] for c in antibody_ids]
    receptor_chains = [model[c] for c in receptor_ids]

    contacts4 = atom_pairs(antibody_chains, receptor_chains, 4.0)
    contacts5 = atom_pairs(antibody_chains, receptor_chains, 5.0)
    polar35 = [
        row for row in atom_pairs(antibody_chains, receptor_chains, 3.5)
        if row[2].element in {"N", "O", "S"} and row[5].element in {"N", "O", "S"}
    ]

    # Unique residue-residue contacts and their minimum distance.
    residue_pairs = {}
    for ca, ra, aa, cb, rb, ab, distance in contacts5:
        key = (ca, residue_label(ra), cb, residue_label(rb))
        if key not in residue_pairs or distance < residue_pairs[key]:
            residue_pairs[key] = distance
    for (ca, ra_label, cb, rb_label), distance in sorted(residue_pairs.items()):
        all_residue_pair_rows.append(
            {
                "copy": copy_name,
                "antibody_chain": ca,
                "antibody_role": CHAIN_ROLE[ca],
                "antibody_residue": ra_label,
                "receptor_chain": cb,
                "receptor_role": CHAIN_ROLE[cb],
                "receptor_residue": rb_label,
                "min_distance_A": distance,
            }
        )

    interface = {}
    for ca, ra, aa, cb, rb, ab, distance in contacts4:
        interface.setdefault(ca, set()).add(residue_label(ra))
        interface.setdefault(cb, set()).add(residue_label(rb))

    for ca, ra, aa, cb, rb, ab, distance in contacts4:
        all_contact_rows.append(
            {
                "copy": copy_name,
                "antibody_chain": ca,
                "antibody_residue": residue_label(ra),
                "antibody_atom": aa.get_name(),
                "receptor_chain": cb,
                "receptor_residue": residue_label(rb),
                "receptor_atom": ab.get_name(),
                "distance_A": distance,
            }
        )

    sasa_complex = sasa(antibody_ids + receptor_ids, f"{copy_name}_complex")
    sasa_antibody = sasa(antibody_ids, f"{copy_name}_antibody")
    sasa_receptor = sasa(receptor_ids, f"{copy_name}_receptor")
    buried = sasa_antibody + sasa_receptor - sasa_complex

    by_chain_pair = {}
    for ca, ra, aa, cb, rb, ab, distance in contacts4:
        key = (ca, cb)
        by_chain_pair[key] = by_chain_pair.get(key, 0) + 1

    summary_rows.append(
        {
            "copy": copy_name,
            "atom_contacts_lt_4A": len(contacts4),
            "residue_pairs_lt_5A": len(residue_pairs),
            "polar_atom_contacts_lt_3.5A": len(polar35),
            "min_distance_A": min(row[6] for row in contacts5),
            "interface_residues_total": sum(len(v) for v in interface.values()),
            "interface_residues_heavy": len(interface.get(antibody_ids[0], set())),
            "interface_residues_light": len(interface.get(antibody_ids[1], set())),
            "interface_residues_CALCRL": len(interface.get(receptor_ids[0], set())),
            "interface_residues_RAMP1": len(interface.get(receptor_ids[1], set())),
            "atom_contacts_heavy_CALCRL": by_chain_pair.get((antibody_ids[0], receptor_ids[0]), 0),
            "atom_contacts_heavy_RAMP1": by_chain_pair.get((antibody_ids[0], receptor_ids[1]), 0),
            "atom_contacts_light_CALCRL": by_chain_pair.get((antibody_ids[1], receptor_ids[0]), 0),
            "atom_contacts_light_RAMP1": by_chain_pair.get((antibody_ids[1], receptor_ids[1]), 0),
            "SASA_complex_A2": sasa_complex,
            "SASA_antibody_A2": sasa_antibody,
            "SASA_receptor_A2": sasa_receptor,
            "buried_SASA_A2": buried,
        }
    )
    print("\n", copy_name)
    print("contacts and SASA complete", flush=True)
    for key, value in summary_rows[-1].items():
        print(f"{key}: {value}")
    print("interface residues:")
    for chain_id in antibody_ids + receptor_ids:
        print(chain_id, CHAIN_ROLE[chain_id], ",".join(sorted(interface.get(chain_id, set()), key=lambda x: int("".join(c for c in x if c.isdigit()) or 0))))


def write_tsv(path, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


write_tsv(f"{OUT}/6UMG_atom_contacts_4A.tsv", all_contact_rows)
write_tsv(f"{OUT}/6UMG_residue_pairs_5A.tsv", all_residue_pair_rows)
write_tsv(f"{OUT}/6UMG_interface_summary.tsv", summary_rows)

# Reproducibility of interface positions across crystallographic copies.
interfaces = {}
for row in all_contact_rows:
    interfaces.setdefault(row["copy"], {}).setdefault(row["receptor_chain"], set()).add(row["receptor_residue"])
copy1_calcrl = interfaces["copy1"]["C"]
copy2_calcrl = interfaces["copy2"]["c"]
copy1_ramp1 = interfaces["copy1"]["R"]
copy2_ramp1 = interfaces["copy2"]["r"]
print("\nCross-copy receptor interface reproducibility")
print("CALCRL intersection", len(copy1_calcrl & copy2_calcrl), "union", len(copy1_calcrl | copy2_calcrl))
print("RAMP1 intersection", len(copy1_ramp1 & copy2_ramp1), "union", len(copy1_ramp1 | copy2_ramp1))
