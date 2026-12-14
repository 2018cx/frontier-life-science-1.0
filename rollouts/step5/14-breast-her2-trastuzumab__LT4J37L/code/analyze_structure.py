#!/usr/bin/env python3
"""Measure the trastuzumab-HER2 interface in experimental PDB coordinates."""

from __future__ import annotations

import copy
import json
import pathlib
import re

import numpy as np
import pandas as pd
from Bio.PDB import PDBParser, NeighborSearch
from Bio.PDB.SASA import ShrakeRupley


ROOT = pathlib.Path(__file__).resolve().parents[1]
PDB = ROOT / "data" / "pdb"
RESULTS = ROOT / "analysis" / "results"
COMPLEXES = {
    "1N8Z": {"antibody": ["A", "B"], "receptor": ["C"], "cutoff": 4.0, "method": "X-ray"},
    "6OGE": {"antibody": ["D", "E"], "receptor": ["A"], "cutoff": 4.5, "method": "cryo-EM"},
    "8PWH": {"antibody": ["A", "B"], "receptor": ["E"], "cutoff": 4.5, "method": "cryo-EM"},
    "7MN8": {"antibody": ["C", "D"], "receptor": ["B"], "cutoff": 4.5, "method": "cryo-EM"},
    "6BGT": {"antibody": ["A", "B"], "receptor": ["C"], "cutoff": 4.0, "method": "X-ray"},
}


def standard_residues(chain: object) -> list[object]:
    return [residue for residue in chain if residue.id[0] == " "]


def heavy_atoms(chain: object) -> list[object]:
    return [atom for residue in standard_residues(chain) for atom in residue if atom.element != "H"]


def residue_label(residue: object) -> str:
    return f"{residue.resname}{residue.id[1]}{residue.id[2].strip()}"


def parse_uniprot_offsets(path: pathlib.Path) -> dict[str, int]:
    offsets: dict[str, int] = {}
    for line in path.read_text().splitlines():
        if not line.startswith("DBREF"):
            continue
        fields = line.split()
        if len(fields) >= 10 and fields[5] == "UNP" and fields[7] == "ERBB2_HUMAN":
            chain = fields[2]
            pdb_begin = int(fields[3])
            uniprot_begin = int(fields[8])
            offsets[chain] = uniprot_begin - pdb_begin
    return offsets


def parse_quality(path: pathlib.Path) -> dict[str, float | str]:
    text = path.read_text()
    resolution = re.search(r"REMARK   2 RESOLUTION\.\s+([0-9.]+) ANGSTROMS", text)
    free_r = re.search(r"REMARK   3   FREE R VALUE\s+:\s+([0-9.]+)", text)
    experiment = re.search(r"^(EXPDTA)\s+(.+)$", text, re.MULTILINE)
    return {
        "resolution_angstrom": float(resolution.group(1)) if resolution else None,
        "r_free": float(free_r.group(1)) if free_r else None,
        "experiment": experiment.group(2).strip() if experiment else None,
    }


def interface_contacts(structure: object, antibody_chains: list[str], receptor_chains: list[str], cutoff: float) -> tuple[pd.DataFrame, float]:
    antibody_atoms = [atom for chain in antibody_chains for atom in heavy_atoms(structure[0][chain])]
    receptor_atoms = [atom for chain in receptor_chains for atom in heavy_atoms(structure[0][chain])]
    search = NeighborSearch(receptor_atoms)
    pairs: set[tuple[str, int, str, str, str, int, str]] = set()
    distances: list[float] = []
    for antibody_atom in antibody_atoms:
        for receptor_atom in search.search(antibody_atom.coord, cutoff):
            antibody_residue = antibody_atom.get_parent()
            receptor_residue = receptor_atom.get_parent()
            distance = float(antibody_atom - receptor_atom)
            distances.append(distance)
            pairs.add((
                antibody_atom.get_parent().get_parent().id,
                antibody_residue.id[1],
                antibody_residue.id[2].strip(),
                antibody_residue.resname,
                receptor_residue.get_parent().id,
                receptor_residue.id[1],
                receptor_residue.resname,
            ))
    rows = []
    for antibody_chain, antibody_number, antibody_insertion, antibody_resname, receptor_chain, receptor_number, receptor_resname in sorted(pairs):
        rows.append({
            "antibody_chain": antibody_chain,
            "antibody_residue": antibody_number,
            "antibody_insertion": antibody_insertion,
            "antibody_resname": antibody_resname,
            "receptor_chain": receptor_chain,
            "receptor_residue": receptor_number,
            "receptor_resname": receptor_resname,
        })
    return pd.DataFrame(rows), min(distances) if distances else float("nan")


def selected_structure(structure: object, chain_ids: list[str]) -> object:
    from Bio.PDB import Structure, Model

    selected = Structure.Structure("selected")
    model = Model.Model(0)
    selected.add(model)
    for chain_id in chain_ids:
        model.add(copy.deepcopy(structure[0][chain_id]))
    return selected


def sasa(structure: object, chain_ids: list[str]) -> float:
    selected = selected_structure(structure, chain_ids)
    calculator = ShrakeRupley(probe_radius=1.4, n_points=100)
    calculator.compute(selected, level="A")
    return float(sum(atom.sasa for atom in selected.get_atoms()))


def cdr_region(chain: str, number: int) -> str | None:
    if chain in {"A", "C"}:
        if 24 <= number <= 34:
            return "CDR-L1"
        if 89 <= number <= 97:
            return "CDR-L3"
    if chain in {"B", "D"}:
        if 31 <= number <= 35:
            return "CDR-H1"
        if 50 <= number <= 65:
            return "CDR-H2"
        if 95 <= number <= 102:
            return "CDR-H3"
    return None


def salt_bridges(structure: object, contacts: pd.DataFrame) -> int:
    positive = {"LYS", "ARG"}
    negative = {"ASP", "GLU"}
    count = 0
    for _, row in contacts.iterrows():
        antibody_residue = structure[0][row.antibody_chain][(" ", int(row.antibody_residue), row.antibody_insertion or " ")]
        receptor_residue = structure[0][row.receptor_chain][(" ", int(row.receptor_residue), " ")]
        antibody_atoms = [atom for atom in antibody_residue if atom.element != "H"]
        receptor_atoms = [atom for atom in receptor_residue if atom.element != "H"]
        polar_pair = (
            antibody_residue.resname in positive and receptor_residue.resname in negative
        ) or (
            antibody_residue.resname in negative and receptor_residue.resname in positive
        )
        if not polar_pair:
            continue
        antibody_polar = [atom for atom in antibody_atoms if atom.element in {"N", "O"}]
        receptor_polar = [atom for atom in receptor_atoms if atom.element in {"N", "O"}]
        if any(float(first - second) <= 4.0 for first in antibody_polar for second in receptor_polar):
            count += 1
    return count


def main() -> None:
    parser = PDBParser(QUIET=True)
    summaries: list[dict[str, object]] = []
    contact_tables: list[pd.DataFrame] = []
    reference_receptor_residues: set[int] | None = None
    for pdb_id, config in COMPLEXES.items():
        path = PDB / f"{pdb_id}.pdb"
        structure = parser.get_structure(pdb_id, path)
        contacts, minimum_distance = interface_contacts(
            structure, config["antibody"], config["receptor"], config["cutoff"]
        )
        offsets = parse_uniprot_offsets(path)
        contacts["receptor_uniprot_position"] = contacts.apply(
            lambda row: int(row.receptor_residue) + offsets.get(row.receptor_chain, 0), axis=1
        )
        contacts["pdb_id"] = pdb_id
        contact_tables.append(contacts)
        antibody_residues = contacts[["antibody_chain", "antibody_residue", "antibody_resname"]].drop_duplicates()
        receptor_residues = contacts[["receptor_chain", "receptor_residue", "receptor_resname", "receptor_uniprot_position"]].drop_duplicates()
        receptor_set = set(receptor_residues.receptor_uniprot_position.astype(int))
        if pdb_id == "1N8Z":
            reference_receptor_residues = receptor_set
        jaccard = None
        if reference_receptor_residues is not None:
            jaccard = len(receptor_set & reference_receptor_residues) / len(receptor_set | reference_receptor_residues)
        antibody_sasa = sasa(structure, config["antibody"])
        receptor_sasa = sasa(structure, config["receptor"])
        complex_sasa = sasa(structure, config["antibody"] + config["receptor"])
        buried_surface = antibody_sasa + receptor_sasa - complex_sasa
        cdr_counts: dict[str, int] = {}
        if pdb_id == "1N8Z":
            for _, row in antibody_residues.iterrows():
                region = cdr_region(row.antibody_chain, int(row.antibody_residue))
                if region:
                    cdr_counts[region] = cdr_counts.get(region, 0) + 1
        summaries.append({
            "pdb_id": pdb_id,
            **parse_quality(path),
            "contact_cutoff_angstrom": config["cutoff"],
            "antibody_chains": "".join(config["antibody"]),
            "receptor_chains": "".join(config["receptor"]),
            "antibody_interface_residues": len(antibody_residues),
            "receptor_interface_residues": len(receptor_residues),
            "minimum_heavy_atom_distance_angstrom": minimum_distance,
            "buried_surface_area_angstrom2": buried_surface,
            "receptor_epitope_jaccard_vs_1N8Z": jaccard,
            "cdr_interface_residue_counts_1N8Z": cdr_counts,
            "salt_bridge_residue_pairs": salt_bridges(structure, contacts),
            "receptor_uniprot_positions": sorted(receptor_set),
        })
        print(pdb_id, summaries[-1])
    pd.concat(contact_tables, ignore_index=True).to_csv(RESULTS / "pdb_interface_contacts.csv", index=False)
    (RESULTS / "pdb_interface_summary.json").write_text(json.dumps(summaries, indent=2) + "\n")


if __name__ == "__main__":
    main()
