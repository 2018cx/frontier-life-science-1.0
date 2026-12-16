#!/usr/bin/env python3
"""Quantify deucravacitinib identity, TYK2 contacts, and primary assay rows."""

import csv
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

ROOT = Path("/app")
RAW = ROOT / "data/raw"
TABLES = ROOT / "analysis/tables"


def identity_key(path):
    mol = Chem.SDMolSupplier(str(path), removeHs=False)[0]
    for atom in mol.GetAtoms():
        atom.SetIsotope(0)
    mol = Chem.RemoveHs(mol)
    return {
        "formula_after_isotope_removal": rdMolDescriptors.CalcMolFormula(mol),
        "nonisomeric_smiles": Chem.MolToSmiles(mol, isomericSmiles=False),
        "connectivity_inchikey": Chem.MolToInchiKey(mol),
    }


identity = {
    "pdb_component_LB7": identity_key(RAW / "structures/LB7_ideal.sdf"),
    "pubchem_CID_134821691": identity_key(RAW / "pubchem/cid134821691.sdf"),
}
identity["same_connectivity"] = (
    identity["pdb_component_LB7"]["connectivity_inchikey"]
    == identity["pubchem_CID_134821691"]["connectivity_inchikey"]
)


def parse_pdb(path):
    atoms = []
    for line in path.read_text().splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            try:
                atoms.append({
                    "record": line[0:6].strip(),
                    "serial": int(line[6:11]),
                    "atom": line[12:16].strip(),
                    "resname": line[17:20].strip(),
                    "chain": line[21],
                    "resseq": int(line[22:26]),
                    "element": line[76:78].strip(),
                    "xyz": np.array([
                        float(line[30:38]), float(line[38:46]), float(line[46:54])
                    ]),
                })
            except (ValueError, IndexError):
                continue
    return atoms


contact_results = {}
for pdb_id in ("6NZP", "6NZQ", "6NZR"):
    atoms = parse_pdb(RAW / f"structures/{pdb_id}.pdb")
    ligand_name = {"6NZP": "LB7", "6NZQ": "LB4", "6NZR": "LAJ"}[pdb_id]
    ligands = [
        a for a in atoms
        if a["record"] == "HETATM" and a["resname"] == ligand_name
        and a["element"] not in ("H", "D")
    ]
    proteins = [
        a for a in atoms if a["record"] == "ATOM" and a["element"] not in ("H", "D")
    ]
    if pdb_id != "6NZP":
        contact_results[pdb_id] = {
            "ligand": ligand_name,
            "ligand_atom_count": len(ligands),
            "note": "Different TYK2-bound compound; retained only as structural search context.",
        }
        continue

    by_residue = defaultdict(list)
    ligand_atom_involvement = defaultdict(int)
    for lig_atom in ligands:
        for protein_atom in proteins:
            if lig_atom["chain"] != protein_atom["chain"]:
                continue
            distance = float(np.linalg.norm(lig_atom["xyz"] - protein_atom["xyz"]))
            if distance <= 4.0:
                by_residue[
                    (protein_atom["chain"], protein_atom["resseq"], protein_atom["resname"])
                ].append({
                    "ligand_atom": lig_atom["atom"],
                    "protein_atom": protein_atom["atom"],
                    "distance_angstrom": round(distance, 3),
                    "polar_atoms": (
                        lig_atom["element"] in ("N", "O")
                        and protein_atom["element"] in ("N", "O")
                    ),
                })
                ligand_atom_involvement[lig_atom["atom"]] += 1

    contacts = []
    for (chain, residue, resname), pairs in sorted(by_residue.items()):
        closest = min(pairs, key=lambda x: x["distance_angstrom"])
        contacts.append({
            "chain": chain,
            "residue_number": residue,
            "residue": resname,
            "closest_distance_angstrom": closest["distance_angstrom"],
            "closest_atoms": closest["ligand_atom"] + "-" + closest["protein_atom"],
            "atom_pairs_within_4A": len(pairs),
            "polar_pairs_within_4A": sum(p["polar_atoms"] for p in pairs),
        })
    contact_results[pdb_id] = {
        "ligand": ligand_name,
        "ligand_atoms": len(ligands),
        "protein_heavy_atoms": len(proteins),
        "residues_within_4A": contacts,
        "ligand_heavy_atoms_in_contact": len(ligand_atom_involvement),
        "note": (
            "Distances are heavy-atom distances from the deposited coordinates; "
            "polar proximity is not assignment of a hydrogen bond."
        ),
    }

assay_ids = [
    1579111, 1579112, 1579113, 1579114, 1579115, 1579116, 1579117,
    1579023, 1579024, 1579030, 1579031, 1579032, 1579033, 1579034,
    1579035, 1579036, 1579037, 1579038,
]
assay_rows = []
for aid in assay_ids:
    path = RAW / f"pubchem/AID{aid}_csv"
    rows = list(csv.reader(path.open()))
    matches = [row for row in rows if len(row) > 12 and row[2] == "134821691"]
    if not matches:
        continue
    # Replicate rows have the same standardized value in these tables.
    row = matches[0]
    assay_rows.append({
        "AID": aid,
        "outcome": row[4],
        "standardized_value_uM": float(row[8]),
        "standard_type": row[9],
        "relation": row[10],
        "original_value": float(row[11]),
        "original_unit": row[12],
        "replicate_rows": len(matches),
    })

# Ratios use only matched direction (larger ratio means less potent against
# the comparator). Bounds are retained as inequalities for truncated >10 uM rows.
def row_for(aid):
    return next(x for x in assay_rows if x["AID"] == aid)


base = row_for(1579115)
ratios = {}
for aid in (1579117, 1579112, 1579114):
    comparison = row_for(aid)
    ratios[str(aid)] = comparison["standardized_value_uM"] / base["standardized_value_uM"]
ratios["PBMC_vs_TYK2_IFNalpha_AID1579030"] = {}
pbmc_base = row_for(1579030)
for aid in (1579033, 1579034, 1579035, 1579032):
    comparison = row_for(aid)
    ratios["PBMC_vs_TYK2_IFNalpha_AID1579030"][str(aid)] = (
        comparison["standardized_value_uM"] / pbmc_base["standardized_value_uM"]
    )
ratios["whole_blood_vs_TYK2_IFNalpha_AID1579024"] = {}
wb_base = row_for(1579024)
for aid in (1579037, 1579038, 1579036):
    comparison = row_for(aid)
    ratios["whole_blood_vs_TYK2_IFNalpha_AID1579024"][str(aid)] = (
        comparison["standardized_value_uM"] / wb_base["standardized_value_uM"]
    )
ratios["AID_labels"] = {
    "1579115": "recombinant TYK2 JH2 IC50",
    "1579117": "recombinant JAK1 JH2 IC50",
    "1579112": "recombinant JAK2 JH1 IC50 (>10 uM)",
    "1579114": "recombinant TYK2 JH1 IC50 (>10 uM)",
    "1579024": "whole-blood IFNalpha/TYK2 pathway IC50",
    "1579030": "PBMC IFNalpha/TYK2 pathway IC50",
    "1579032": "TF1 EPO/JAK2 pathway IC50 (>10 uM)",
    "1579033": "PBMC IL2/JAK1-JAK3 pathway IC50",
    "1579034": "PBMC IL6/JAK1 pathway IC50",
    "1579035": "PBMC IL13/JAK1 pathway IC50",
    "1579036": "whole-blood TPO/JAK2 pathway IC50 (>10 uM)",
    "1579037": "whole-blood IL2/JAK1-JAK3 pathway IC50",
    "1579038": "whole-blood IL6/JAK1-JAK2 pathway IC50",
}

output = {
    "identity": identity,
    "contacts": contact_results,
    "assay_rows": assay_rows,
    "ratios_to_TYK2_JH2_IC50": ratios,
}
with open(TABLES / "drug_evidence.json", "w") as handle:
    json.dump(output, handle, indent=2)

print("IDENTITY", json.dumps(identity, indent=2))
print("\n6NZP CONTACTS")
for contact in contact_results["6NZP"]["residues_within_4A"]:
    print(contact)
print("\nASSAYS")
for row in assay_rows:
    print(row)
print("\nRATIOS", json.dumps(ratios, indent=2))
