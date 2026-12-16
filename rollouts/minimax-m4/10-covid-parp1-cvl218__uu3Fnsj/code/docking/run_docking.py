#!/usr/bin/env python3
"""Run the prepared Vina benchmark and calculate the co-crystal redocking RMSD."""

from __future__ import annotations

import json
import re
import subprocess
from pathlib import Path

from meeko import PDBQTMolecule, RDKitMolCreate
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign

ROOT = Path("/app/analysis/docking")
PREP = ROOT / "prepared"
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)
VINA = ROOT / "bin" / "vina"
CONFIG = json.loads((PREP / "vina_box.json").read_text())


def run(name):
    out = OUT / f"{name}_out.pdbqt"
    log = OUT / f"{name}.log"
    command = [
        str(VINA), "--receptor", CONFIG["receptor"], "--ligand", str(PREP / f"{name}.pdbqt"),
        "--center_x", str(CONFIG["center_x"]), "--center_y", str(CONFIG["center_y"]),
        "--center_z", str(CONFIG["center_z"]), "--size_x", str(CONFIG["size_x"]),
        "--size_y", str(CONFIG["size_y"]), "--size_z", str(CONFIG["size_z"]),
        "--exhaustiveness", str(CONFIG["exhaustiveness"]), "--num_modes", str(CONFIG["num_modes"]),
        "--energy_range", str(CONFIG["energy_range"]), "--seed", "2025", "--out", str(out),
    ]
    with open(log, "w") as handle:
        subprocess.run(command, check=True, stdout=handle, stderr=subprocess.STDOUT)
    text = log.read_text()
    scores = [float(x) for x in re.findall(r"^\s*\d+\s+(-?\d+(?:\.\d+)?)\s+", text, flags=re.M)]
    return out, scores


def crystal_reference():
    template = Chem.MolFromMolFile(ROOT / "inputs" / "KYY_ideal.sdf", removeHs=False)
    crystal = Chem.MolFromPDBFile(ROOT / "inputs" / "6NRG_KYY_crystal.pdb", removeHs=False, sanitize=False)
    return AllChem.AssignBondOrdersFromTemplate(Chem.RemoveHs(template), crystal)


def redocking_rmsds(output):
    pdbqt = PDBQTMolecule(output.read_text())
    molecule = RDKitMolCreate.from_pdbqt_mol(pdbqt)[0]
    molecule = Chem.RemoveHs(molecule)
    reference = crystal_reference()
    return [float(rdMolAlign.CalcRMS(molecule, reference, prbId=i))
            for i in range(molecule.GetNumConformers())]


def main():
    rows = []
    for name in ["KYY_crystal", "CVL218_protonated", "CVL218_neutral", "olaparib", "benzamide"]:
        output, scores = run(name)
        row = {"ligand": name, "best_vina_kcal_mol": scores[0],
               "all_mode_scores": json.dumps(scores)}
        if name == "KYY_crystal":
            rmsds = redocking_rmsds(output)
            row["all_mode_heavy_atom_rmsd_to_crystal_A"] = json.dumps(rmsds)
            row["best_mode_heavy_atom_rmsd_to_crystal_A"] = rmsds[0]
            row["minimum_mode_heavy_atom_rmsd_to_crystal_A"] = min(rmsds)
        rows.append(row)
        print(row, flush=True)
    (OUT / "vina_results.csv").write_text(
        "ligand,best_vina_kcal_mol,all_mode_scores,all_mode_heavy_atom_rmsd_to_crystal_A,best_mode_heavy_atom_rmsd_to_crystal_A,minimum_mode_heavy_atom_rmsd_to_crystal_A\n"
        + "\n".join(
            ",".join(str(row.get(key, "")) for key in [
                "ligand", "best_vina_kcal_mol", "all_mode_scores",
                "all_mode_heavy_atom_rmsd_to_crystal_A",
                "best_mode_heavy_atom_rmsd_to_crystal_A",
                "minimum_mode_heavy_atom_rmsd_to_crystal_A"])
            for row in rows
        ) + "\n"
    )


if __name__ == "__main__":
    main()
