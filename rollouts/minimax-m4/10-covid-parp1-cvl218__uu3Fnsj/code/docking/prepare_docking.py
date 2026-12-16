#!/usr/bin/env python3
"""Prepare a PARP1 catalytic-domain benchmark and CVL218 for Vina.

The receptor is the 1.7-A human PARP1 catalytic-domain structure 6NRG. Its
co-crystallized benzofuran-7-carboxamide ligand KYY is used for a redocking
control. CVL218 is prepared in the protonated secondary-amine state expected
for the hydrochloride at physiological pH; the neutral form is also prepared
as a sensitivity analysis.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from meeko import MoleculePreparation, PDBQTWriterLegacy
from rdkit import Chem
from rdkit.Chem import AllChem

ROOT = Path("/app/analysis/docking")
IN = ROOT / "inputs"
OUT = ROOT / "prepared"
OUT.mkdir(parents=True, exist_ok=True)


def add_3d(mol, seed):
    mol = Chem.AddHs(mol, addCoords=True)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.useSmallRingTorsions = True
    status = AllChem.EmbedMolecule(mol, params)
    if status != 0:
        raise RuntimeError(f"Embedding failed with status {status}")
    AllChem.MMFFOptimizeMolecule(mol, maxIters=1000)
    return mol


def write_pdbqt(mol, path):
    prep = MoleculePreparation()
    setups = prep.prepare(mol)
    if len(setups) != 1:
        raise RuntimeError(f"Expected one ligand setup, got {len(setups)}")
    pdbqt, ok, message = PDBQTWriterLegacy.write_string(setups[0])
    if not ok:
        raise RuntimeError(message)
    Path(path).write_text(pdbqt)


def crystal_kYY():
    template = Chem.MolFromMolFile(IN / "KYY_ideal.sdf", removeHs=False)
    crystal = Chem.MolFromPDBFile(IN / "6NRG_KYY_crystal.pdb", removeHs=False, sanitize=False)
    assigned = AllChem.AssignBondOrdersFromTemplate(Chem.RemoveHs(template), crystal)
    Chem.SanitizeMol(assigned)
    return Chem.AddHs(assigned, addCoords=True)


def main():
    records = []
    kyy = crystal_kYY()
    write_pdbqt(kyy, OUT / "KYY_crystal.pdbqt")
    records.append({"name": "KYY_crystal", "smiles": Chem.MolToSmiles(Chem.RemoveHs(kyy)),
                    "charge": Chem.GetFormalCharge(kyy), "source": "RCSB 6NRG"})

    neutral = Chem.MolFromSmiles("CNCC1=CC=C(C=C1)C2=CC3=CC(=CC(=C3O2)C(=O)N)F")
    protonated = Chem.MolFromSmiles("C[NH2+]CC1=CC=C(C=C1)C2=CC3=CC(=CC(=C3O2)C(=O)N)F")
    olaparib = Chem.MolFromMolFile(IN / "olaparib.sdf", removeHs=True)
    benzamide = Chem.MolFromMolFile(IN / "benzamide.sdf", removeHs=True)
    for name, mol, seed in [
        ("CVL218_neutral", neutral, 202501),
        ("CVL218_protonated", protonated, 202502),
        ("olaparib", olaparib, 202503),
        ("benzamide", benzamide, 202504),
    ]:
        mol3d = add_3d(mol, seed)
        write_pdbqt(mol3d, OUT / f"{name}.pdbqt")
        records.append({"name": name, "smiles": Chem.MolToSmiles(Chem.RemoveHs(mol3d)),
                        "charge": Chem.GetFormalCharge(mol3d), "source": "PubChem/RDKit ETKDGv3"})

    # Box centered on the crystallographic ligand.
    conformer = kyy.GetConformer()
    coords = np.asarray([list(conformer.GetAtomPosition(i)) for i in range(kyy.GetNumAtoms())])
    center = coords.mean(axis=0)
    config = {
        "receptor": str(IN / "6NRG_receptor.pdbqt"),
        "center_x": float(center[0]),
        "center_y": float(center[1]),
        "center_z": float(center[2]),
        "size_x": 20.0,
        "size_y": 20.0,
        "size_z": 20.0,
        "exhaustiveness": 16,
        "num_modes": 9,
        "energy_range": 4,
    }
    (OUT / "vina_box.json").write_text(json.dumps(config, indent=1))
    (OUT / "ligands.json").write_text(json.dumps(records, indent=1))
    print(json.dumps(records, indent=1))
    print(json.dumps(config, indent=1))


if __name__ == "__main__":
    main()
