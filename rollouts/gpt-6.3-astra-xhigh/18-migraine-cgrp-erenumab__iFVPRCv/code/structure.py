import json

import numpy as np
from Bio.Align import PairwiseAligner
from Bio.PDB import PDBParser, Superimposer
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist


parser = PDBParser(QUIET=True)
erenumab_complex = parser.get_structure("6UMG", "analysis/6UMG.pdb")[0]
cgrp_complex = parser.get_structure("6E3Y", "analysis/6E3Y.pdb")[0]
drug_sequences = json.load(open("analysis/inn.json"))


def protein_residues(chain):
    return [residue for residue in chain if residue.id[0] == " "]


def protein_sequence(chain):
    return "".join(seq1(residue.resname) for residue in protein_residues(chain))


def heavy_protein_atoms(chain):
    return [
        atom
        for residue in protein_residues(chain)
        for atom in residue
        if atom.element not in ("H", "D")
    ]


# The deposited Fab chains contain variable domains followed by constant-domain
# residues.  The therapeutic sequence file gives the mature variable domains.
for chain_id, seq_key, length in [
    ("H", "HeavySequence", 130),
    ("L", "LightSequence", 110),
]:
    deposited = protein_sequence(erenumab_complex[chain_id])[:length]
    reference = drug_sequences[seq_key]
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -0.1
    alignment = aligner.align(deposited, reference)[0]
    identical = sum(a == b for a, b in zip(deposited, reference))
    print(
        "Fab sequence",
        chain_id,
        "variable residues",
        len(deposited),
        "drug residues",
        len(reference),
        "identities",
        identical,
        "alignment score",
        alignment.score,
    )


# Direct heavy-atom interface measurements in the X-ray model.
for target_id, target_name in [("C", "CALCRL"), ("R", "RAMP1")]:
    target_atoms = heavy_protein_atoms(erenumab_complex[target_id])
    for antibody_id in ["H", "L"]:
        antibody_atoms = heavy_protein_atoms(erenumab_complex[antibody_id])
        distances = cdist(
            np.array([atom.coord for atom in antibody_atoms]),
            np.array([atom.coord for atom in target_atoms]),
        )
        for cutoff in [4.0, 5.0]:
            i, j = np.where(distances < cutoff)
            residue_pairs = {
                (
                    antibody_atoms[a].get_parent().id[1],
                    antibody_atoms[a].get_parent().resname,
                    target_atoms[b].get_parent().id[1],
                    target_atoms[b].get_parent().resname,
                )
                for a, b in zip(i, j)
            }
            print(
                "interface",
                "Fab chain",
                antibody_id,
                "target",
                target_name,
                "cutoff_A",
                cutoff,
                "heavy_atom_pairs",
                len(i),
                "residue_pairs",
                len(residue_pairs),
                "Fab_residues",
                len({p[0] for p in residue_pairs}),
                "target_residues",
                len({p[2] for p in residue_pairs}),
                "minimum_A",
                distances.min(),
            )


# Fit the CALCRL extracellular domain in the Fab complex to the same domain
# in a CGRP-bound active-receptor structure, then measure peptide/Fab overlap.
reference_atoms = []
fit_atoms = []
for residue_number in range(23, 134):
    try:
        fixed = erenumab_complex["C"][(" ", residue_number, " ")]
        moving = cgrp_complex["R"][(" ", residue_number, " ")]
    except KeyError:
        continue
    for atom_name in ["N", "CA", "C"]:
        if atom_name in fixed and atom_name in moving:
            reference_atoms.append(fixed[atom_name])
            fit_atoms.append(moving[atom_name])

superimposer = Superimposer()
superimposer.set_atoms(reference_atoms, fit_atoms)
print(
    "ECD fit atoms",
    len(reference_atoms),
    "ECD backbone RMSD_A",
    superimposer.rms,
)

rotation, translation = superimposer.rotran
peptide_atoms = heavy_protein_atoms(cgrp_complex["P"])
peptide_coordinates = np.array([atom.coord for atom in peptide_atoms]) @ rotation + translation
variable_fab_atoms = []
for chain_id, max_residue in [("H", 130), ("L", 110)]:
    variable_fab_atoms.extend(
        atom
        for atom in heavy_protein_atoms(erenumab_complex[chain_id])
        if atom.get_parent().id[1] <= max_residue
    )
overlap_distances = cdist(
    peptide_coordinates,
    np.array([atom.coord for atom in variable_fab_atoms]),
)
for cutoff in [2.0, 4.0, 8.0]:
    peptide_indices, fab_indices = np.where(overlap_distances < cutoff)
    residue_pairs = {
        (
            peptide_atoms[peptide_index].get_parent().id[1],
            peptide_atoms[peptide_index].get_parent().resname,
            variable_fab_atoms[fab_index].get_parent().id[1],
            variable_fab_atoms[fab_index].get_parent().resname,
        )
        for peptide_index, fab_index in zip(peptide_indices, fab_indices)
    }
    print(
        "CGRP-to-Fab superposition",
        "cutoff_A",
        cutoff,
        "atom_pairs",
        len(peptide_indices),
        "residue_pairs",
        len(residue_pairs),
    )
