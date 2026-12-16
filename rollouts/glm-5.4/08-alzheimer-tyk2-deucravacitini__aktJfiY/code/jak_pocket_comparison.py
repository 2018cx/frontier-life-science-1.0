"""Sequence mapping and rigid pose-transfer test for JAK-family selectivity.

Pose transfer is a structural compatibility test, not a binding measurement.
AlphaFold coordinates are used only for homologs; the query is the experimental
6NZP TYK2 complex.
"""
from pathlib import Path
import json
import numpy as np
from Bio import Align
from Bio.PDB import PDBParser, Selection
from Bio.SVDSuperimposer import SVDSuperimposer

ROOT = Path("/app/analysis")
contacts = json.loads((ROOT / "6NZP_heavy_contacts.json").read_text())["A"]
contact_residues = {int(x["residue"][3:]) for x in contacts}
accs = {"JAK1": "P23458", "JAK2": "O60674", "JAK3": "P52333", "TYK2_AF": "P29597"}
parser = PDBParser(QUIET=True)
models = {name: parser.get_structure(name, str(ROOT / f"AF-{acc}.pdb"))[0] for name, acc in accs.items()}

def sequence(model):
    residues = [r for r in models["TYK2_AF"].get_residues()] if model is models["TYK2_AF"] else list(model.get_residues())
    three_to_one = {
        "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
        "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
        "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
        "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    }
    return "".join(three_to_one.get(r.resname, "X") for r in residues), residues

sequences, residue_lists = {}, {}
for name, model in models.items():
    sequences[name], residue_lists[name] = sequence(model)

aligner = Align.PairwiseAligner()
aligner.mode = "global"
aligner.open_gap_score = -11
aligner.extend_gap_score = -1
aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")

def map_positions(source, target):
    alignment = aligner.align(sequences["TYK2_AF"], sequences[target])[0]
    mapping = {}
    for (qs, qe), (ts, te) in zip(alignment.aligned[0], alignment.aligned[1]):
        for offset in range(qe - qs):
            mapping[qs + offset] = ts + offset
    return mapping, alignment

def atom_key(residue, atom_name):
    if atom_name not in residue:
        return None
    return residue[atom_name].coord

experimental = parser.get_structure("6NZP", str(ROOT / "6NZP.pdb"))[0]["A"]
exp_ligand = next(r for r in experimental.get_residues() if r.resname == "LB7")
exp_ligand_coords = np.array([a.coord for a in exp_ligand if a.element != "H"])

# AlphaFold and the crystal have unrelated coordinate origins. First move the
# experimental pose into the AlphaFold TYK2 frame; only then transfer to a
# homolog. This TYK2-to-TYK2 operation is the required positive control.
exp_backbone, af_backbone = [], []
for pos in sorted(contact_residues):
    exp_residue = next(
        (r for r in experimental.get_residues() if r.id[1] == pos), None
    )
    af_residue = residue_lists["TYK2_AF"][pos - 1]
    if exp_residue is None:
        continue
    for atom_name in ("N", "CA", "C"):
        if atom_name in exp_residue and atom_name in af_residue:
            exp_backbone.append(exp_residue[atom_name].coord)
            af_backbone.append(af_residue[atom_name].coord)
exp_to_af = SVDSuperimposer()
exp_to_af.set(np.array(exp_backbone), np.array(af_backbone))
exp_to_af.run()
exp_rotation, exp_translation = exp_to_af.get_rotran()
exp_to_af_rmsd = float(exp_to_af.get_rms())
output = {"method": "rigid backbone pose transfer; prediction only", "proteins": {}}

for target in accs:
    mapping, alignment = map_positions("TYK2_AF", target)
    mapped = {pos: mapping[pos - 1] for pos in contact_residues if pos - 1 in mapping}
    identity_rows = []
    for pos in sorted(contact_residues):
        if pos in mapped:
            identity_rows.append({
                "TYK2": f"{sequences['TYK2_AF'][pos - 1]}{pos}",
                target: f"{sequences[target][mapped[pos]]}{mapped[pos] + 1}",
                "identical": sequences["TYK2_AF"][pos - 1] == sequences[target][mapped[pos]],
            })
    query_coords, target_coords = [], []
    for pos, tpos in mapped.items():
        for atom_name in ("N", "CA", "C"):
            q = atom_key(residue_lists["TYK2_AF"][pos - 1], atom_name)
            t = atom_key(residue_lists[target][tpos], atom_name)
            if q is not None and t is not None:
                query_coords.append(q)
                target_coords.append(t)
    query_coords, target_coords = np.array(query_coords), np.array(target_coords)
    sup = SVDSuperimposer()
    sup.set(query_coords, target_coords)
    sup.run()
    rotation, translation = sup.get_rotran()
    # get_rotran maps target -> source; invert it for source -> target.
    transferred = (exp_ligand_coords - exp_translation) @ exp_rotation.T
    if target != "TYK2_AF":
        transferred = (transferred - translation) @ rotation.T

    protein_coords = np.array([
        a.coord for a in models[target].get_atoms()
        if a.element != "H"
    ])
    # Only assess the local region; the transformed ligand defines this region.
    center = transferred.mean(axis=0)
    protein_coords = protein_coords[np.linalg.norm(protein_coords - center, axis=1) < 12]
    distances = np.linalg.norm(transferred[:, None, :] - protein_coords[None, :, :], axis=2)
    clashes = int((distances < 2.5).sum())
    close_contacts = int((distances < 4.0).sum())
    minimum = float(distances.min()) if distances.size else None
    if target == "TYK2_AF":
        control = (exp_ligand_coords - exp_translation) @ exp_rotation.T
        rmsd = float(np.sqrt(np.mean(np.sum((transferred - control) ** 2, axis=1))))
    else:
        rmsd = None
    result = {
        "alignment_score": float(alignment.score),
        "pocket_backbone_rmsd_A": float(sup.get_rms()),
        "experimental_to_AF_backbone_rmsd_A": exp_to_af_rmsd,
        "mapped_contact_residues": identity_rows,
        "fraction_contact_residues_identical": float(np.mean([x["identical"] for x in identity_rows])),
        "transferred_ligand_rmsd_to_experimental_A": rmsd,
        "heavy_atom_pairs_below_2.5_A": clashes,
        "heavy_atom_pairs_below_4.0_A": close_contacts,
        "minimum_heavy_atom_distance_A": minimum,
    }
    output["proteins"][target] = result
    print("\n", target, json.dumps(result, indent=2))

(ROOT / "JAK_pocket_pose_transfer.json").write_text(json.dumps(output, indent=2))
