import re
import copy
import numpy as np
from Bio.PDB import PDBParser

DATA = "/app/analysis/data"
_BIOMT = re.compile(r"REMARK 350\s+BIOMT(\d)\s+(\d+)\s+(.*)")


def parse_biomt(path):
    rows = {}
    for line in open(path):
        m = _BIOMT.match(line)
        if not m:
            continue
        row, idx, vals = int(m.group(1)), int(m.group(2)), [float(x) for x in m.group(3).split()]
        rows.setdefault(idx, {})[row] = vals
    out = []
    for idx in sorted(rows):
        m3 = np.array([rows[idx][1], rows[idx][2], rows[idx][3]])
        out.append((m3[:, :3], m3[:, 3]))
    return out


def load_tetramer(pdb_id):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure(pdb_id, f"{DATA}/{pdb_id}.pdb")
    model = structure[0]
    transforms = parse_biomt(f"{DATA}/{pdb_id}.pdb")
    existing = {c.id for c in model.get_chains()}
    if {"A", "B", "C", "D"} <= existing or len(transforms) < 2:
        return model
    rotation, translation = transforms[1]
    for chain_id, new_id in (("A", "C"), ("B", "D")):
        new_chain = copy.deepcopy(model[chain_id])
        new_chain.id = new_id
        for residue in new_chain.get_unpacked_list():
            atoms = residue.get_unpacked_list() if residue.is_disordered() else residue.get_list()
            for atom in atoms:
                atom.transform(rotation, translation)
        model.add(new_chain)
    return model


def protein_residues(entity):
    return [r for r in entity.get_residues() if r.id[0] == " "]


def ligand_residues(entity, name=None):
    out = []
    for r in entity.get_residues():
        if r.id[0] in (" ", "W"):
            continue
        if name and r.get_resname() != name:
            continue
        out.append(r)
    return out


def residue_atoms(residue, all_altlocs=False):
    if residue.is_disordered() == 2:
        atoms = []
        for child in residue.get_unpacked_list():
            atoms.extend(residue_atoms(child, all_altlocs))
        return atoms
    if all_altlocs:
        atoms = []
        for item in residue.get_unpacked_list():
            if hasattr(item, "get_unpacked_list") and item.is_disordered() == 1:
                atoms.extend(item.get_unpacked_list())
            else:
                atoms.append(item)
        return atoms
    return list(residue.get_atoms())
