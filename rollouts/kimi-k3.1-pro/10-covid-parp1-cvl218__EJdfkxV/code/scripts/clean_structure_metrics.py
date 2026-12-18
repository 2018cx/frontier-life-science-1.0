import hashlib
import json
import re
from pathlib import Path

import gemmi
import numpy as np
from meeko import PDBQTMolecule, RDKitMolCreate
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[2]
STRUCTURE = ROOT / "data/raw/4R6E.cif"
structure = gemmi.read_structure(str(STRUCTURE))
chain = structure[0]["A"]
reference_ligand = next(residue for residue in chain if residue.name == "3JD")
reference_coordinates = np.array([[atom.pos.x, atom.pos.y, atom.pos.z] for atom in reference_ligand])
protein_atoms = []
for residue in chain:
    if residue.het_flag == "A":
        for atom in residue:
            protein_coord = np.array([atom.pos.x, atom.pos.y, atom.pos.z])
            protein_atoms.append((residue.name, residue.seqid.num, atom.name, protein_coord))


def audit(directory):
    directory = Path(directory).resolve()
    if directory.name == "docking_validation":
        return {}, {"note": "The independent run was validated by run_docking.py; legacy receptor fixed-coordinate contacts are separately audited only for the preserved final run."}
    records = []
    scores = {}
    for prefix, filename in [("reference", "reference_3JD"), ("CVL218", "CVL218")]:
        poses = list(PDBQTMolecule.from_file(str(directory / f"{filename}_poses.pdbqt")))
        recovered = RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file(str(directory / f"{filename}_poses.pdbqt")))[0]
        smiles = Chem.MolToSmiles(Chem.RemoveHs(recovered))
        scores[prefix] = []
        print("LIGAND", prefix, "smiles", smiles, "conformers", recovered.GetNumConformers(), flush=True)
        for rank, pose in enumerate(poses, start=1):
            xyz = np.asarray(pose._positions)[rank - 1, pose._atoms["atom_type"] != "HD"]
            contacts = []
            for residue, residue_number, atom_name, protein_xyz in protein_atoms:
                distance = np.linalg.norm(xyz - protein_xyz, axis=1).min()
                if distance < 4.5:
                    contacts.append({
                        "residue": f"{residue}{residue_number}", "atom": atom_name,
                        "min_distance": round(float(distance), 3),
                    })
            score = float(pose._pose_data["free_energies"][rank - 1])
            scores[prefix].append(score)
            centroid_distance = np.linalg.norm(xyz.mean(axis=0) - reference_coordinates.mean(axis=0))
            records.append({
                "name": prefix, "rank": rank, "vina_score": score,
                "centroid_to_cocrystal": float(centroid_distance), "contacts": contacts,
            })
        raw_scores = [float(value) for value in re.findall(
            r"REMARK VINA RESULT:\s+([-\d.]+)", (directory / f"{filename}_poses.pdbqt").read_text()
        )]
        assert scores[prefix] == raw_scores and len(raw_scores) == 9
    result = {
        "input_directory": str(directory), "reference_scores": scores["reference"],
        "CVL218_scores": scores["CVL218"],
        "centroid_distances": {
            "reference_top": records[0]["centroid_to_cocrystal"],
            "CVL218_top": records[9]["centroid_to_cocrystal"],
        },
        "pose_sha256": {
            name: hashlib.sha256((directory / f"{name}_poses.pdbqt").read_bytes()).hexdigest()
            for name in ["reference_3JD", "CVL218"]
        },
        "interpretation_limit": "Geometric pose audit, not an atom-matched RMSD or a measured affinity.",
    }
    print("SUMMARY", json.dumps(result), flush=True)
    return records, result


records, result = audit(ROOT / "analysis/docking")
(ROOT / "analysis/tables/docking_contacts.json").write_text(json.dumps(records, indent=2))
(ROOT / "analysis/tables/docking_scores.json").write_text(json.dumps(result, indent=2))
