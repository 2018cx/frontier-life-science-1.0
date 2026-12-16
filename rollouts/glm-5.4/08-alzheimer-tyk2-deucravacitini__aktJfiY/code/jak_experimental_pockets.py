"""Experimental TYK2/JAK1/JAK2 pocket compatibility test.

The ligand pose from 6NZP is transferred using equivalent pocket backbone atoms.
Alternative-ligand TYK2 4WOV is the positive control. This remains a rigid structural
prediction and does not measure affinity or selectivity.
"""
from pathlib import Path
import json
import numpy as np
from Bio.PDB import PDBParser
from Bio.SVDSuperimposer import SVDSuperimposer

ROOT = Path("/app/analysis")
parser = PDBParser(QUIET=True)
source = parser.get_structure("6NZP", str(ROOT / "6NZP.pdb"))[0]["A"]
ligand = next(r for r in source.get_residues() if r.resname == "LB7")
ligand_coords = np.array([a.coord for a in ligand if a.element != "H"])
contact_positions = sorted({
    int(x["residue"][3:])
    for x in json.loads((ROOT / "6NZP_heavy_contacts.json").read_text())["A"]
})
af_maps = json.loads((ROOT / "JAK_pocket_pose_transfer.json").read_text())["proteins"]

def residue_at(structure, position):
    for residue in structure.get_residues():
        if residue.id[1] == position and residue.id[0] == " ":
            return residue
    return None

output = {"method": "rigid transfer to experimental apo pockets; prediction only", "proteins": {}}
for target_name, pdb in [("TYK2_control", "4WOV"), ("JAK1_apo", "4L00"), ("JAK2_apo", "4FVP")]:
    target = parser.get_structure(pdb, str(ROOT / f"{pdb}.pdb"))[0]
    target_chain = next(target.get_chains())
    if target_name == "TYK2_control":
        mapping = {pos: pos for pos in contact_positions}
    else:
        rows = af_maps[target_name.replace("_apo", "")]["mapped_contact_residues"]
        mapping = {
            int(row["TYK2"][1:]): int(row[target_name.replace("_apo", "")][1:])
            for row in rows
        }
    source_coords, target_coords = [], []
    used = []
    for source_pos, target_pos in mapping.items():
        sr, tr = residue_at(source, source_pos), residue_at(target_chain, target_pos)
        if sr is None or tr is None:
            continue
        for atom_name in ("N", "CA", "C"):
            if atom_name in sr and atom_name in tr:
                source_coords.append(sr[atom_name].coord)
                target_coords.append(tr[atom_name].coord)
        used.append((source_pos, target_pos))
    sup = SVDSuperimposer()
    sup.set(np.array(source_coords), np.array(target_coords))
    sup.run()
    rotation, translation = sup.get_rotran()
    # Biopython's get_rotran returns the target-to-source transform. Invert it
    # for source-to-target coordinates: (x - translation) @ rotation.T.
    transferred = (ligand_coords - translation) @ rotation.T
    protein_coords = np.array([
        a.coord for a in target_chain.get_atoms()
        if a.element != "H" and a.get_parent().id[0] == " "
    ])
    center = transferred.mean(axis=0)
    protein_coords = protein_coords[np.linalg.norm(protein_coords - center, axis=1) < 12]
    distances = np.linalg.norm(
        transferred[:, None, :] - protein_coords[None, :, :], axis=2
    )
    result = {
        "pdb": pdb,
        "pocket_backbone_rmsd_A": float(sup.get_rms()),
        "mapped_backbone_atoms": len(source_coords),
        "heavy_atom_pairs_below_2.5_A": int((distances < 2.5).sum()),
        "heavy_atom_pairs_below_4.0_A": int((distances < 4.0).sum()),
        "minimum_heavy_atom_distance_A": float(distances.min()) if distances.size else None,
    }
    output["proteins"][target_name] = result
    print(target_name, json.dumps(result))
(ROOT / "JAK_experimental_pocket_pose_transfer.json").write_text(json.dumps(output, indent=2))
