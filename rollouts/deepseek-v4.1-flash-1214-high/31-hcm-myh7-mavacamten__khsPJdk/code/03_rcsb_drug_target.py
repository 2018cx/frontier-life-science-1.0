#!/usr/bin/env python3
"""Analyze drug identity, binding contacts, and ATP-pocket separation in RCSB structures."""

import gzip
import json
import math
import shlex
from collections import Counter, defaultdict
from pathlib import Path

import requests

DATA = Path("/app/analysis/data")
OUT = Path("/app/analysis/results")
RCSB = DATA / "rcsb"
OUT.mkdir(parents=True, exist_ok=True)

ENTRIES = {
    "8QYP": "reported apo pre-powerstroke motor domain",
    "8QYQ": "reported mavacamten-bound pre-powerstroke S1",
    "8QYR": "reported mavacamten-bound pre-powerstroke motor domain",
    "9GZ1": "reported mavacamten-bound interacting-heads motif",
    "9GZ2": "reported mavacamten-bound primed motor domain",
    "9YP9": "reported mavacamten-bound interacting heads, S2 undocked",
    "9YR7": "reported mavacamten-bound interacting heads, S2 docked",
}
THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "SEC": "U", "PYL": "O",
}
ACTIVE_SITE_COMPS = {"ADP", "ATP", "BEF", "VO4", "PO4", "MG"}


def parse_atoms(path):
    atoms = []
    in_atom = False
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("_atom_site.group_PDB"):
                in_atom = True
                continue
            if not in_atom:
                continue
            if not (line.startswith("ATOM ") or line.startswith("HETATM ")):
                if atoms:
                    break
                continue
            t = shlex.split(line)
            if len(t) < 20 or t[20] != "1":
                continue
            atoms.append(
                {
                    "group": t[0],
                    "element": t[2],
                    "atom": t[3],
                    "alt": t[4],
                    "comp": t[5],
                    "label_chain": t[6],
                    "label_seq": t[8],
                    "xyz": tuple(float(t[i]) for i in (10, 11, 12)),
                    "occ": float(t[13]),
                    "auth_seq": t[16],
                    "auth_chain": t[18],
                    "auth_atom": t[19],
                }
            )
    return atoms


def deduplicate_altlocs(atoms):
    """Choose the highest-occupancy conformer for each duplicated atom."""
    chosen = {}
    for atom in atoms:
        if atom["element"] == "H":
            continue
        key = (
            atom["group"], atom["label_chain"], atom["label_seq"], atom["atom"]
        )
        if key not in chosen or atom["occ"] > chosen[key]["occ"]:
            chosen[key] = atom
    return list(chosen.values())


def distance(a, b):
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def ligand_groups(atoms, comp):
    groups = defaultdict(list)
    for atom in atoms:
        if atom["group"] == "HETATM" and atom["comp"] == comp:
            groups[(atom["label_chain"], atom["label_seq"])].append(atom)
    return groups


def contact_analysis(atoms, ligand, pdb_chain, cutoff=4.0):
    protein = [
        a for a in atoms
        if a["group"] == "ATOM"
        and a["label_chain"] == pdb_chain
        and a["element"] != "H"
    ]
    residue_dist = {}
    residue_atoms = {}
    for p in protein:
        d = min(distance(p["xyz"], l["xyz"]) for l in ligand)
        key = (p["auth_seq"], p["comp"])
        if key not in residue_dist or d < residue_dist[key]:
            residue_dist[key] = d
            residue_atoms[key] = (p["auth_atom"], min(ligand, key=lambda l: distance(p["xyz"], l["xyz"]))["auth_atom"])
    contacts = [
        {
            "pdb_residue": int(pos),
            "residue": comp,
            "min_heavy_atom_distance_A": round(d, 3),
            "protein_atom": residue_atoms[(pos, comp)][0],
            "ligand_atom": residue_atoms[(pos, comp)][1],
        }
        for (pos, comp), d in sorted(residue_dist.items(), key=lambda x: int(x[0][0]))
        if d <= cutoff
    ]
    return contacts


def numbering_shift(atoms, chain, uniprot_sequence):
    """Find UniProt_position = author_residue_number + shift for one chain."""
    observed = {
        int(a["auth_seq"]): THREE_TO_ONE.get(a["comp"])
        for a in atoms
        if a["group"] == "ATOM"
        and a["label_chain"] == chain
        and a["atom"] == "CA"
    }
    scores = {
        shift: sum(
            1
            for pdb_pos, aa in observed.items()
            if 1 <= pdb_pos + shift <= len(uniprot_sequence)
            and uniprot_sequence[pdb_pos + shift - 1] == aa
        )
        for shift in range(-50, 51)
    }
    shift = max(scores, key=scores.get)
    return shift, scores[shift], len(observed)


uniprot = json.loads((DATA / "uniprot_P12883.json").read_text())
uniprot_seq = uniprot["sequence"]["value"]

entry_results = []
all_contacts = Counter()
offsets = []
binding_geometry = []
for entry, reported_state in ENTRIES.items():
    atoms = deduplicate_altlocs(parse_atoms(RCSB / f"{entry}.cif.gz"))
    xb2 = ligand_groups(atoms, "XB2")
    result = {
        "pdb": entry,
        "reported_state": reported_state,
        "xb2_ligand_copies": len(xb2),
        "xb2_heavy_atoms_per_copy": sorted(len(v) for v in xb2.values()),
    }
    if xb2:
        copies = []
        for (label_chain, label_seq), ligand_atoms in sorted(xb2.items()):
            # Select the protein chain nearest to this ligand.
            protein_chains = {
                a["label_chain"] for a in atoms if a["group"] == "ATOM"
            }
            nearest_chain = min(
                protein_chains,
                key=lambda chain: min(
                    distance(p["xyz"], l["xyz"])
                    for p in atoms
                    if p["group"] == "ATOM"
                    and p["label_chain"] == chain
                    and p["element"] != "H"
                    for l in ligand_atoms
                ),
            )
            shift, matching, tested = numbering_shift(atoms, nearest_chain, uniprot_seq)
            offsets.append(
                {
                    "pdb": entry,
                    "protein_label_chain": nearest_chain,
                    "uniprot_position_minus_pdb_position": shift,
                    "matching_ca_residues": matching,
                    "tested_ca_residues": tested,
                }
            )
            contacts = contact_analysis(atoms, ligand_atoms, nearest_chain)
            for c in contacts:
                c["uniprot_position"] = c["pdb_residue"] + shift
                all_contacts[c["uniprot_position"]] += 1
            copies.append(
                {
                    "ligand_label_chain": label_chain,
                    "ligand_label_seq": label_seq,
                    "nearest_protein_chain": nearest_chain,
                    "contacts_le_4A": contacts,
                }
            )
        result["copies"] = copies

        # Distance from every drug copy to nucleotide/phosphate atoms. The
        # global minimum is conservative because unrelated copies are farther.
        active = [
            a for a in atoms
            if a["group"] == "HETATM"
            and a["comp"] in ACTIVE_SITE_COMPS
            and a["element"] != "H"
        ]
        if active:
            closest = min(
                (distance(l["xyz"], a["xyz"]), a["comp"], a["atom"])
                for copy in xb2.values()
                for l in copy
                for a in active
            )
            result["min_distance_xb2_to_adp_phosphate_or_mg_A"] = round(closest[0], 3)
            result["closest_active_site_atom"] = {
                "component": closest[1],
                "atom": closest[2],
            }
    entry_results.append(result)

# Fetch identity records at analysis time so the atom-compound identity is
# reproducible rather than inferred from the three-letter ligand code.
pubchem = requests.get(
    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/117761397/"
    "property/Title,MolecularFormula,ConnectivitySMILES,IsomericSMILES,InChIKey/JSON",
    timeout=30,
).json()["PropertyTable"]["Properties"][0]
rcsb = requests.get(
    "https://data.rcsb.org/rest/v1/core/chemcomp/XB2", timeout=30
).json()
rcsb_name = rcsb["chem_comp"]["name"]
rcsb_formula = rcsb["chem_comp"]["formula"]
rcsb_descriptors = rcsb.get("pdbx_chem_comp_descriptor", [])
if isinstance(rcsb_descriptors, dict):
    rcsb_descriptors = [rcsb_descriptors]
rcsb_inchikey = next(
    (
        d.get("descriptor")
        for d in rcsb_descriptors
        if str(d.get("type", "")).lower() == "inchikey"
    ),
    None,
)

summary = {
    "drug_identity": {
        "pubchem_cid": 117761397,
        "pubchem_title": pubchem["Title"],
        "pubchem_formula": pubchem["MolecularFormula"],
        "pubchem_inchikey": pubchem["InChIKey"],
        "rcsb_ligand_code": "XB2",
        "rcsb_name": rcsb_name,
        "rcsb_formula": rcsb_formula,
        "rcsb_inchikey": rcsb_inchikey,
        "identical_inchikey": rcsb_inchikey == pubchem["InChIKey"],
    },
    "sequence_numbering_checks": offsets,
    "structures": entry_results,
    "contact_site_union_le_4A": [
        {"uniprot_position": pos, "structures_with_contact": count}
        for pos, count in sorted(all_contacts.items())
    ],
}
(OUT / "rcsb_analysis.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
