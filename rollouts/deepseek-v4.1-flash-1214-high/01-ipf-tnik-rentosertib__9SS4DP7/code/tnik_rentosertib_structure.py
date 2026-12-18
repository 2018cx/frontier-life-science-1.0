#!/usr/bin/env python3
"""Audit the TNIK-rentosertib crystal structure and compare it with ATP ligands."""

from __future__ import annotations

from pathlib import Path
import gzip
import json
import xml.etree.ElementTree as ET

import gemmi
import numpy as np
from scipy.spatial import cKDTree


ROOT = Path("/app")
DATA = ROOT / "data" / "drug"
OUT = ROOT / "analysis"
TARGET = DATA / "8ZML.cif"
LIGAND = "A1D8H"
PROTEIN_ATOMS = {"C", "N", "O", "S", "P", "F", "CL", "BR", "I"}


def heavy_atoms(residue):
    return [a for a in residue if a.element.name.upper() != "H"]


def protein_residues(chain):
    return [r for r in chain if r.entity_type == gemmi.EntityType.Polymer]


def find_chain(structure, name):
    for chain in structure[0]:
        if chain.name == name:
            return chain
    raise KeyError(name)


def find_ligand(chain, name=LIGAND):
    for residue in chain:
        if residue.name == name:
            return residue
    raise KeyError(name)


def ca_coordinates(chain):
    result = {}
    for residue in protein_residues(chain):
        atom = residue.find_atom("CA", "*")
        if atom is not None:
            result[residue.seqid.num] = np.array([atom.pos.x, atom.pos.y, atom.pos.z])
    return result


def kabsch(moving: np.ndarray, target: np.ndarray):
    """Return rotation/translation mapping moving coordinates onto target."""
    cm = moving.mean(axis=0)
    ct = target.mean(axis=0)
    p = moving - cm
    q = target - ct
    u, _, vt = np.linalg.svd(p.T @ q)
    rot = vt.T @ u.T
    if np.linalg.det(rot) < 0:
        vt[-1, :] *= -1
        rot = vt.T @ u.T
    transformed = p @ rot.T + ct
    rmsd = float(np.sqrt(np.mean(np.sum((transformed - target) ** 2, axis=1))))
    return rot, cm, ct, rmsd


def transform(coords: np.ndarray, rot, cm, ct):
    return (coords - cm) @ rot.T + ct


def residue_contact_table(receptor_chain, ligand, cutoff=4.5):
    lig = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in heavy_atoms(ligand)])
    rows = []
    for residue in protein_residues(receptor_chain):
        atoms = heavy_atoms(residue)
        if not atoms:
            continue
        xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in atoms])
        dist = np.sqrt(((xyz[:, None, :] - lig[None, :, :]) ** 2).sum(axis=2))
        dmin = float(dist.min())
        if dmin <= cutoff:
            i, j = np.unravel_index(np.argmin(dist), dist.shape)
            n_pairs = int((dist <= cutoff).sum())
            rows.append(
                {
                    "resnum": residue.seqid.num,
                    "resname": residue.name,
                    "min_structure_distance_A": dmin,
                    "protein_atom": atoms[i].name,
                    "ligand_atom": heavy_atoms(ligand)[j].name,
                    "heavy_atom_pairs_within_cutoff": n_pairs,
                }
            )
    return rows


def polar_contacts(receptor_chain, ligand, cutoff=3.5):
    rows = []
    for residue in protein_residues(receptor_chain):
        for pa in heavy_atoms(residue):
            if pa.element.name.upper() not in {"N", "O", "S"}:
                continue
            pxyz = np.array([pa.pos.x, pa.pos.y, pa.pos.z])
            for la in heavy_atoms(ligand):
                if la.element.name.upper() not in {"N", "O", "S"}:
                    continue
                lxyz = np.array([la.pos.x, la.pos.y, la.pos.z])
                distance = float(np.linalg.norm(pxyz - lxyz))
                if distance <= cutoff:
                    rows.append(
                        {
                            "resnum": residue.seqid.num,
                            "resname": residue.name,
                            "protein_atom": pa.name,
                            "ligand_atom": la.name,
                            "distance_A": distance,
                        }
                    )
    return sorted(rows, key=lambda x: x["distance_A"])


def compare_nucleotide(target_chain_name, nucleotide_cif, nucleotide_name):
    target_st = gemmi.read_structure(str(TARGET))
    target_chain = find_chain(target_st, target_chain_name)
    rent = find_ligand(target_chain)
    moving_st = gemmi.read_structure(str(DATA / nucleotide_cif))
    moving_chain = find_chain(moving_st, "A")
    moving_ca = ca_coordinates(moving_chain)
    target_ca = ca_coordinates(target_chain)
    keys = sorted(set(moving_ca) & set(target_ca))
    moving_xyz = np.array([moving_ca[k] for k in keys])
    target_xyz = np.array([target_ca[k] for k in keys])
    rot, cm, ct, rmsd = kabsch(moving_xyz, target_xyz)
    nucleotide = find_ligand(moving_chain, nucleotide_name)
    ncoords_raw = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in heavy_atoms(nucleotide)])
    ncoords = transform(ncoords_raw, rot, cm, ct)
    rcoords = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in heavy_atoms(rent)])
    nearest_n = cKDTree(rcoords).query(ncoords)[0]
    nearest_r = cKDTree(ncoords).query(rcoords)[0]
    n_contacts = {r["resnum"] for r in residue_contact_table(target_chain, rent)}
    # Contact residues for the original nucleotide in its own frame.
    nt_residues = {
        r.seqid.num: r
        for r in protein_residues(moving_chain)
    }
    nt_contacts = set()
    for number, residue in nt_residues.items():
        for pa in heavy_atoms(residue):
            p = np.array([pa.pos.x, pa.pos.y, pa.pos.z])
            if np.min(np.linalg.norm(ncoords_raw - p, axis=1)) <= 4.5:
                nt_contacts.add(number)
                break
    overlap = n_contacts & nt_contacts
    union = n_contacts | nt_contacts
    return {
        "target_chain": target_chain_name,
        "nucleotide_structure": nucleotide_cif.replace(".cif", ""),
        "nucleotide_component": nucleotide_name,
        "aligned_ca_count": len(keys),
        "tnik_backbone_rmsd_A": rmsd,
        "centroid_distance_rentosertib_to_nucleotide_A": float(
            np.linalg.norm(rcoords.mean(axis=0) - ncoords.mean(axis=0))
        ),
        "nucleotide_heavy_atoms": int(len(ncoords)),
        "rentosertib_heavy_atoms": int(len(rcoords)),
        "nucleotide_atoms_within_2A_of_rentosertib": int((nearest_n <= 2.0).sum()),
        "nucleotide_atoms_within_3A_of_rentosertib": int((nearest_n <= 3.0).sum()),
        "rentosertib_atoms_within_2A_of_nucleotide": int((nearest_r <= 2.0).sum()),
        "rentosertib_atoms_within_3A_of_nucleotide": int((nearest_r <= 3.0).sum()),
        "mean_nearest_distance_nucleotide_to_rentosertib_A": float(nearest_n.mean()),
        "mean_nearest_distance_rentosertib_to_nucleotide_A": float(nearest_r.mean()),
        "rentosertib_contact_residues_4p5A": sorted(n_contacts),
        "nucleotide_contact_residues_4p5A": sorted(nt_contacts),
        "contact_jaccard_4p5A": float(len(overlap) / len(union)) if union else 0.0,
        "nucleotide_polar_contacts_3p5A": polar_contacts(
            moving_chain, nucleotide, cutoff=3.5
        ),
    }


def parse_ligand_validation(path):
    root = ET.fromstring(gzip.open(path, "rb").read())
    rows = []
    for element in root.iter():
        if element.tag.endswith("ModelledSubgroup") and element.attrib.get("resname") == LIGAND:
            rows.append(
                {
                    key: float(value)
                    if key in {
                        "rscc",
                        "rsr",
                        "EDIAm",
                        "OPIA",
                        "owab",
                        "avgoccu",
                        "mogul_bonds_rmsz",
                        "mogul_angles_rmsz",
                    }
                    else value
                    for key, value in element.attrib.items()
                }
            )
    return rows


def main():
    st = gemmi.read_structure(str(TARGET))
    entry = {
        "structure": "PDB 8ZML",
        "method": "X-ray diffraction",
        "resolution_A": 2.489,
        "ligand_component": LIGAND,
        "ligand_name_in_pdb_definition": "Rentosertib",
        "uniprot": "Q9UKE5",
        "validation_subgroups": parse_ligand_validation(DATA / "8ZML_validation.xml.gz"),
        "copies": {},
        "atp_comparisons": [],
    }
    for chain_name in ["A", "B"]:
        chain = find_chain(st, chain_name)
        lig = find_ligand(chain)
        atoms = heavy_atoms(lig)
        contacts = residue_contact_table(chain, lig)
        polar = polar_contacts(chain, lig)
        entry["copies"][chain_name] = {
            "rentosertib_heavy_atoms": len(atoms),
            "occupancy": sorted({float(a.occ) for a in atoms}),
            "mean_ligand_b_iso_A2": float(np.mean([a.b_iso for a in atoms])),
            "protein_contact_residue_count_4p5A": len(contacts),
            "protein_contact_residues_4p5A": contacts,
            "polar_contacts_within_3p5A": polar,
        }
    # Both deposited 8ZML copies are compared with independently deposited
    # nucleotide-bound TNIK structures.
    for target_chain, cif, comp in [
        ("A", "7XZR.cif", "ANP"),
        ("B", "7XZR.cif", "ANP"),
        ("A", "8WM0.cif", "ADN"),
        ("B", "8WM0.cif", "ADN"),
    ]:
        entry["atp_comparisons"].append(compare_nucleotide(target_chain, cif, comp))

    path = OUT / "tnik_rentosertib_structure.json"
    path.write_text(json.dumps(entry, indent=2) + "\n")
    # Compact terminal summary plus full JSON retained.
    compact = {
        "structure": entry["structure"],
        "resolution_A": entry["resolution_A"],
        "validation": entry["validation_subgroups"],
        "copies": {
            k: {
                "occupancy": v["occupancy"],
                "mean_ligand_b_A2": v["mean_ligand_b_iso_A2"],
                "contacts_4p5A": [
                    f'{x["resname"]}{x["resnum"]}:{x["min_structure_distance_A"]:.2f}'
                    for x in v["protein_contact_residues_4p5A"]
                ],
                "polar_contacts_3p5A": v["polar_contacts_within_3p5A"],
            }
            for k, v in entry["copies"].items()
        },
        "atp_comparisons": entry["atp_comparisons"],
    }
    print(json.dumps(compact, indent=2))


if __name__ == "__main__":
    main()
