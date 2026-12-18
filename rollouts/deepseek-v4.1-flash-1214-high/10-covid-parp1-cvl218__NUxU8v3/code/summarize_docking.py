#!/usr/bin/env python3
"""Audit the structural prediction for CVL218 in human PARP1 (PDB 7KK5)."""
from pathlib import Path
import re

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdFMCS

D = Path("/app/analysis/cvl218")


def scores(log_name):
    text = (D / log_name).read_text()
    return [float(x) for x in re.findall(r"^\s*\d+\s+(-?\d+\.\d+)\s+", text, re.M)]


def aligned_mcs_rmsd(a, b):
    result = rdFMCS.FindMCS(
        [a, b],
        atomCompare=rdFMCS.AtomCompare.CompareElements,
        bondCompare=rdFMCS.BondCompare.CompareAny,
        ringMatchesRingOnly=False,
        completeRingsOnly=False,
        timeout=10,
    )
    ma = a.GetSubstructMatch(result.queryMol, False)
    mb = b.GetSubstructMatch(result.queryMol, False)
    ca = np.array([list(a.GetConformer().GetAtomPosition(i)) for i in ma])
    cb = np.array([list(b.GetConformer().GetAtomPosition(i)) for i in mb])
    centered_a = ca - ca.mean(axis=0)
    centered_b = cb - cb.mean(axis=0)
    u, _, vt = np.linalg.svd(centered_b.T @ centered_a)
    rotation = u @ vt
    if np.linalg.det(rotation) < 0:
        u[:, -1] *= -1
        rotation = u @ vt
    aligned = centered_b @ rotation + ca.mean(axis=0)
    return result.numAtoms, np.sqrt(np.mean(np.sum((aligned - ca) ** 2, axis=1)))


print("Docking scores in Vina units from the saved logs")
print("CVL218 modes:", scores("vina_cvl218.log"))
print("Niraparib positive-control modes:", scores("vina_niraparib.log"))

# The 3JD residue in 7KK5 is the crystallographic niraparib ligand in chain A.
native_lines = [
    line for line in (D / "7KK5.pdb").read_text().splitlines()
    if line.startswith("HETATM") and line[17:20] == "3JD" and line[21] == "A"
]
native = Chem.MolFromPDBBlock(
    "\n".join(native_lines), proximityBonding=True, sanitize=False, removeHs=True)
docked_niraparib = next(iter(
    Chem.SDMolSupplier(str(D / "niraparib_docked.sdf"), removeHs=True)))
docked_cvl = next(iter(
    Chem.SDMolSupplier(str(D / "cvl218_docked.sdf"), removeHs=True)))

n_atoms, rmsd = aligned_mcs_rmsd(native, docked_niraparib)
print(f"Niraparib redocked versus crystallographic pose: {n_atoms} atoms, RMSD {rmsd:.3f} A")
n_atoms, rmsd = aligned_mcs_rmsd(native, docked_cvl)
print(f"CVL218 shared scaffold versus crystallographic niraparib pose: "
      f"{n_atoms} atoms, RMSD {rmsd:.3f} A")

# Heavy-atom polar distances in the top CVL218 pose.
protein_polar = []
for line in (D / "receptor_A.pdb").read_text().splitlines():
    if line.startswith("ATOM") and line[16] in " A" and line[76:78].strip() in {"N", "O"}:
        protein_polar.append((
            line[17:20].strip(), int(line[22:26]), line[12:16].strip(),
            line[76:78].strip(),
            np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]),
        ))
for atom in docked_cvl.GetAtoms():
    if atom.GetSymbol() not in {"N", "O"}:
        continue
    coord = np.array(docked_cvl.GetConformer().GetAtomPosition(atom.GetIdx()))
    nearest = sorted((np.linalg.norm(coord - x[4]), x) for x in protein_polar)[:3]
    print(
        f"CVL218 {atom.GetSymbol()}{atom.GetIdx()}: " +
        ", ".join(f"{x[0]}{x[1]} {x[2]} {distance:.2f} A" for distance, x in nearest)
    )
