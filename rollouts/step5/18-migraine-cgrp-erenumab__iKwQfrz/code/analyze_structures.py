#!/usr/bin/env python3
import json
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from Bio import Align
from Bio.Align import substitution_matrices
from Bio.PDB import Chain, MMCIFParser, Model, NeighborSearch, Structure
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1
from Bio.SVDSuperimposer import SVDSuperimposer


DATA = Path("/app/data")
OUT = Path("/app/analysis/structures")
OUT.mkdir(parents=True, exist_ok=True)


def load_structure(pdb_id):
    return MMCIFParser(QUIET=True).get_structure(pdb_id, DATA / f"pdb_{pdb_id}.cif")


def standard_residues(chain):
    return [residue for residue in chain if residue.id[0] == " "]


def chain_sequence(chain):
    return "".join(seq1(residue.resname) for residue in standard_residues(chain))


def subset_structure(structure, chain_ids):
    result = Structure.Structure("subset")
    model = Model.Model(0)
    result.add(model)
    for chain_id in chain_ids:
        source_chain = structure[0][chain_id]
        target_chain = Chain.Chain(chain_id)
        for residue in standard_residues(source_chain):
            target_chain.add(residue.copy())
        model.add(target_chain)
    return result


def sasa(structure, chain_ids, n_points=200):
    subset = subset_structure(structure, chain_ids)
    ShrakeRupley(n_points=n_points).compute(subset, level="S")
    return float(subset.sasa)


def buried_surface_area(structure, group_a, group_b, n_points=200):
    return (sasa(structure, group_a, n_points) + sasa(structure, group_b, n_points) - sasa(structure, group_a + group_b, n_points)) / 2


def atoms_for_chains(structure, chain_ids):
    return [atom for chain_id in chain_ids for residue in standard_residues(structure[0][chain_id]) for atom in residue.get_atoms() if atom.element != "H"]


def contact_analysis(structure, chain_a, chain_b, cutoff=4.0):
    atoms_a = atoms_for_chains(structure, chain_a)
    atoms_b = atoms_for_chains(structure, chain_b)
    neighbors = NeighborSearch(atoms_b)
    pairs = []
    for atom_a in atoms_a:
        for atom_b in neighbors.search(atom_a.coord, cutoff, level="A"):
            distance = float(np.linalg.norm(atom_a.coord - atom_b.coord))
            pairs.append((atom_a, atom_b, distance))
    residues_a = {atom.get_parent().id for atom, _, _ in pairs}
    residues_b = {atom.get_parent().id for atom, _, _ in pairs}
    min_distance = min((distance for _, _, distance in pairs), default=None)
    return {
        "atom_pairs": len(pairs),
        "residues_a": residues_a,
        "residues_b": residues_b,
        "min_distance": min_distance,
        "pairs": pairs,
    }


def pairwise_identity(sequence_a, sequence_b):
    aligner = Align.PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    score = aligner.score(sequence_a, sequence_b)
    alignment = aligner.align(sequence_a, sequence_b)[0]
    matches = 0
    aligned = 0
    for (start_a, end_a), (start_b, end_b) in zip(alignment.aligned[0], alignment.aligned[1]):
        segment_a = sequence_a[start_a:end_a]
        segment_b = sequence_b[start_b:end_b]
        aligned += len(segment_a)
        matches += sum(a == b for a, b in zip(segment_a, segment_b))
    return {"score": float(score), "aligned_positions": aligned, "matches": matches, "identity": matches / aligned}


def common_ca_superposition(fixed_chain, moving_chain):
    fixed_residues = {residue.id: residue for residue in standard_residues(fixed_chain)}
    moving_residues = {residue.id: residue for residue in standard_residues(moving_chain)}
    common = sorted(set(fixed_residues) & set(moving_residues))
    fixed = np.array([fixed_residues[residue_id]["CA"].coord for residue_id in common if "CA" in fixed_residues[residue_id]])
    moving = np.array([moving_residues[residue_id]["CA"].coord for residue_id in common if "CA" in moving_residues[residue_id]])
    supers = SVDSuperimposer()
    supers.set(fixed, moving)
    supers.run()
    return supers, len(common)


def transform_atoms(atoms, supers):
    rotation, translation = supers.get_rotran()
    return [(atom, np.dot(atom.coord, rotation) + translation) for atom in atoms]


def min_distance_transformed(transformed_a, atoms_b):
    if not transformed_a or not atoms_b:
        return None, 0, 0, 0
    coords_b = np.array([atom.coord for atom in atoms_b])
    distances = []
    for _, coord in transformed_a:
        distances.append(float(np.min(np.linalg.norm(coords_b - coord, axis=1))))
    distances = np.array(distances)
    return float(distances.min()), int((distances < 2.5).sum()), int((distances < 4.0).sum()), int((distances < 5.0).sum())


def variable_domain_atoms(structure, heavy_chain, light_chain):
    atoms = []
    for chain_id, max_residue in [(heavy_chain, 120), (light_chain, 107)]:
        for residue in standard_residues(structure[0][chain_id]):
            if residue.id[1] <= max_residue:
                atoms.extend(atom for atom in residue.get_atoms() if atom.element != "H")
    return atoms


def cdr_loop_atoms(structure, heavy_chain, light_chain):
    ranges = {
        heavy_chain: [(26, 35), (50, 65), (100, 115)],
        light_chain: [(24, 34), (50, 56), (90, 97)],
    }
    atoms = []
    for chain_id, chain_ranges in ranges.items():
        for residue in standard_residues(structure[0][chain_id]):
            if any(start <= residue.id[1] <= end for start, end in chain_ranges):
                atoms.extend(atom for atom in residue.get_atoms() if atom.element != "H")
    return atoms


def residue_label(chain_id, residue_id):
    residue = STRUCTURES["6UMG"][0][chain_id][residue_id]
    return f"{residue.resname}{residue_id[1]}{residue_id[2].strip()}"


STRUCTURES = {pdb_id: load_structure(pdb_id) for pdb_id in ["6UMG", "6UMH", "6UMI", "6UMJ", "7KNT", "7KNU"]}
complex_structure = STRUCTURES["6UMG"]
entry_6umg = json.loads((DATA / "pdb_6UMG_entry.json").read_text())
resolution = entry_6umg["rcsb_entry_info"]["resolution_combined"][0]
method = entry_6umg["rcsb_entry_info"]["experimental_method"]

cif = MMCIF2Dict(str(DATA / "pdb_6UMG.cif"))
assemblies = []
for index, assembly_id in enumerate(cif.get("_pdbx_struct_assembly_gen.assembly_id", [])):
    assemblies.append({
        "assembly_id": assembly_id,
        "oper_expression": cif["_pdbx_struct_assembly_gen.oper_expression"][index],
        "asym_id_list": cif["_pdbx_struct_assembly_gen.asym_id_list"][index],
    })

summary = {
    "pdb_id": "6UMG",
    "method": method,
    "resolution_angstrom": resolution,
    "title": entry_6umg["struct"]["title"],
    "assemblies": assemblies,
    "copies": [],
}

for copy_name, antibody_chains, calcrl_chain, ramp1_chain in [
    ("copy_1", ["H", "L"], "C", "R"),
    ("copy_2", ["h", "l"], "c", "r"),
]:
    receptor_chains = [calcrl_chain, ramp1_chain]
    contacts = contact_analysis(complex_structure, antibody_chains, receptor_chains)
    contacts_calcrl = contact_analysis(complex_structure, antibody_chains, [calcrl_chain])
    contacts_ramp1 = contact_analysis(complex_structure, antibody_chains, [ramp1_chain])
    receptor_internal = contact_analysis(complex_structure, [calcrl_chain], [ramp1_chain])
    bsa = buried_surface_area(complex_structure, antibody_chains, receptor_chains, 200)
    bsa_calcrl = buried_surface_area(complex_structure, antibody_chains, [calcrl_chain], 200)
    bsa_ramp1 = buried_surface_area(complex_structure, antibody_chains, [ramp1_chain], 200)
    bsa_receptor_internal = buried_surface_area(complex_structure, [calcrl_chain], [ramp1_chain], 200)
    contact_rows = []
    for atom_a, atom_b, distance in contacts["pairs"]:
        residue_a = atom_a.get_parent()
        residue_b = atom_b.get_parent()
        contact_rows.append({
            "antibody_chain": atom_a.get_parent().get_parent().id,
            "antibody_residue": residue_a.resname,
            "antibody_residue_number": residue_a.id[1],
            "antibody_insertion_code": residue_a.id[2].strip(),
            "antibody_atom": atom_a.name,
            "receptor_chain": atom_b.get_parent().get_parent().id,
            "receptor_residue": residue_b.resname,
            "receptor_residue_number": residue_b.id[1],
            "receptor_insertion_code": residue_b.id[2].strip(),
            "receptor_atom": atom_b.name,
            "distance_angstrom": distance,
        })
    pd.DataFrame(contact_rows).to_csv(OUT / f"{copy_name}_interface_contacts.tsv", sep="\t", index=False)
    antibody_residues = sorted({(row["antibody_chain"], row["antibody_residue_number"], row["antibody_insertion_code"]) for row in contact_rows})
    receptor_residues = sorted({(row["receptor_chain"], row["receptor_residue_number"], row["receptor_insertion_code"]) for row in contact_rows})
    charged_pairs = set()
    polar_pairs = 0
    for atom_a, atom_b, distance in contacts["pairs"]:
        residue_a = atom_a.get_parent()
        residue_b = atom_b.get_parent()
        if distance <= 3.5 and atom_a.element in {"N", "O"} and atom_b.element in {"N", "O"}:
            polar_pairs += 1
        if residue_a.resname in {"ASP", "GLU"} and residue_b.resname in {"LYS", "ARG"}:
            charged_pairs.add((residue_a.id[1], residue_b.id[1]))
        if residue_b.resname in {"ASP", "GLU"} and residue_a.resname in {"LYS", "ARG"}:
            charged_pairs.add((residue_b.id[1], residue_a.id[1]))
    copy_summary = {
        "copy": copy_name,
        "antibody_chains": antibody_chains,
        "calcrl_chain": calcrl_chain,
        "ramp1_chain": ramp1_chain,
        "interface_atom_pairs_lt_4A": contacts["atom_pairs"],
        "interface_min_distance_angstrom": contacts["min_distance"],
        "antibody_contact_residues": antibody_residues,
        "receptor_contact_residues": receptor_residues,
        "calcrl_contact_residue_count": len(contacts_calcrl["residues_b"]),
        "ramp1_contact_residue_count": len(contacts_ramp1["residues_b"]),
        "polar_atom_pairs_lt_3_5A": polar_pairs,
        "opposite_charge_residue_pairs": sorted(charged_pairs),
        "buried_surface_area_antibody_receptor_A2": bsa,
        "buried_surface_area_antibody_calcrl_A2": bsa_calcrl,
        "buried_surface_area_antibody_ramp1_A2": bsa_ramp1,
        "buried_surface_area_calcrl_ramp1_A2": bsa_receptor_internal,
        "receptor_internal_atom_pairs_lt_4A": receptor_internal["atom_pairs"],
    }
    summary["copies"].append(copy_summary)
    print(copy_name, "contacts", contacts["atom_pairs"], "BSA", bsa, "CALCRL", bsa_calcrl, "RAMP1", bsa_ramp1, flush=True)

summary["copies"][0]["buried_surface_area_antibody_receptor_A2_npoints_100"] = buried_surface_area(complex_structure, ["H", "L"], ["C", "R"], 100)
summary["copies"][0]["buried_surface_area_antibody_receptor_A2_npoints_400"] = buried_surface_area(complex_structure, ["H", "L"], ["C", "R"], 400)

copy_distance = contact_analysis(complex_structure, ["H", "L"], ["h", "l"])
summary["inter_copy_fab_min_distance_angstrom"] = copy_distance["min_distance"]
summary["inter_copy_fab_atom_pairs_lt_4A"] = copy_distance["atom_pairs"]

sequence_controls = []
for receptor_chain, uniprot in [("C", "Q16602"), ("R", "O60894")]:
    response = requests.get(f"https://rest.uniprot.org/uniprotkb/{uniprot}.json", timeout=60)
    response.raise_for_status()
    uniprot_sequence = response.json()["sequence"]["value"]
    result = pairwise_identity(chain_sequence(complex_structure[0][receptor_chain]), uniprot_sequence)
    result.update({"receptor_chain": receptor_chain, "uniprot": uniprot, "pdb_chain_sequence": chain_sequence(complex_structure[0][receptor_chain])})
    sequence_controls.append(result)
    print("receptor sequence control", receptor_chain, uniprot, result, flush=True)

for free_pdb in ["6UMH", "6UMI", "6UMJ"]:
    for chain_type, bound_chain, free_chain in [("heavy", "H", "H"), ("light", "L", "L")]:
        result = pairwise_identity(chain_sequence(complex_structure[0][bound_chain]), chain_sequence(STRUCTURES[free_pdb][0][free_chain]))
        result.update({"free_fab_pdb": free_pdb, "chain_type": chain_type})
        sequence_controls.append(result)
        print("Fab sequence control", free_pdb, chain_type, result, flush=True)
summary["sequence_controls"] = sequence_controls

superposition_rows = []
steric_rows = []
for comparison in ["7KNT", "7KNU"]:
    supers, n_common = common_ca_superposition(STRUCTURES[comparison][0]["R"], complex_structure[0]["C"])
    superposition_rows.append({"fixed": comparison, "moving": "6UMG_C", "common_ca": n_common, "rmsd_angstrom": float(supers.get_rms())})
    print("receptor superposition", comparison, n_common, supers.get_rms(), flush=True)
supers_apo_bound, n_common = common_ca_superposition(STRUCTURES["7KNT"][0]["R"], STRUCTURES["7KNU"][0]["R"])
superposition_rows.append({"fixed": "7KNT", "moving": "7KNU", "common_ca": n_common, "rmsd_angstrom": float(supers_apo_bound.get_rms())})

antibody_cgrp_reference = STRUCTURES["7KNU"][0]["P"]
cgrp_receptor_contacts = contact_analysis(STRUCTURES["7KNU"], ["P"], ["R"])
cgrp_contact_residues = {residue_id[1] for residue_id in cgrp_receptor_contacts["residues_b"]}
summary["cgrp_receptor_contact_residues"] = sorted(cgrp_contact_residues)

for copy_name, antibody_chains, calcrl_chain in [("copy_1", ["H", "L"], "C"), ("copy_2", ["h", "l"], "c")]:
    supers, n_common = common_ca_superposition(STRUCTURES["7KNU"][0]["R"], complex_structure[0][calcrl_chain])
    transformed_antibody = transform_atoms(atoms_for_chains(complex_structure, antibody_chains), supers)
    transformed_variable = transform_atoms(variable_domain_atoms(complex_structure, antibody_chains[0], antibody_chains[1]), supers)
    transformed_cdr = transform_atoms(cdr_loop_atoms(complex_structure, antibody_chains[0], antibody_chains[1]), supers)
    cgrp_atoms = atoms_for_chains(STRUCTURES["7KNU"], ["P"])
    min_distance, clashes_2_5, clashes_4, clashes_5 = min_distance_transformed(transformed_antibody, cgrp_atoms)
    variable_min, variable_clashes_2_5, variable_clashes_4, variable_clashes_5 = min_distance_transformed(transformed_variable, cgrp_atoms)
    cdr_min, cdr_clashes_2_5, cdr_clashes_4, cdr_clashes_5 = min_distance_transformed(transformed_cdr, cgrp_atoms)
    antibody_contact_numbers = {residue_number for chain_id, residue_number, insertion_code in summary["copies"][0 if copy_name == "copy_1" else 1]["receptor_contact_residues"] if chain_id == calcrl_chain}
    shared = sorted(antibody_contact_numbers & cgrp_contact_residues)
    row = {
        "copy": copy_name,
        "common_receptor_ca_for_superposition": n_common,
        "receptor_rmsd_angstrom": float(supers.get_rms()),
        "antibody_cgrp_min_atom_distance_angstrom": min_distance,
        "antibody_atoms_with_cgrp_atom_lt_2_5A": clashes_2_5,
        "antibody_atoms_with_cgrp_atom_lt_4A": clashes_4,
        "antibody_atoms_with_cgrp_atom_lt_5A": clashes_5,
        "variable_domain_min_atom_distance_angstrom": variable_min,
        "variable_domain_atoms_with_cgrp_atom_lt_2_5A": variable_clashes_2_5,
        "variable_domain_atoms_with_cgrp_atom_lt_4A": variable_clashes_4,
        "variable_domain_atoms_with_cgrp_atom_lt_5A": variable_clashes_5,
        "cdr_loop_min_atom_distance_angstrom": cdr_min,
        "cdr_loop_atoms_with_cgrp_atom_lt_2_5A": cdr_clashes_2_5,
        "cdr_loop_atoms_with_cgrp_atom_lt_4A": cdr_clashes_4,
        "cdr_loop_atoms_with_cgrp_atom_lt_5A": cdr_clashes_5,
        "n_shared_receptor_contact_residues": len(shared),
        "shared_receptor_contact_residues": shared,
        "n_cgrp_receptor_contact_residues": len(cgrp_contact_residues),
    }
    steric_rows.append(row)
    print("steric overlap", row, flush=True)

pd.DataFrame(superposition_rows).to_csv(OUT / "receptor_superpositions.tsv", sep="\t", index=False)
pd.DataFrame(steric_rows).to_csv(OUT / "antibody_cgrp_steric_overlap.tsv", sep="\t", index=False)
summary["receptor_superpositions"] = superposition_rows
summary["antibody_cgrp_steric_overlap"] = steric_rows
(OUT / "structure_analysis_summary.json").write_text(json.dumps(summary, indent=2))
