import json
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Align
from Bio.Align import substitution_matrices
from Bio.PDB import MMCIFParser, Model, Structure
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.SASA import ShrakeRupley


DATA = Path("/app/data")
OUT = Path("/app/analysis/results")
OUT.mkdir(parents=True, exist_ok=True)
STRUCTURES = ["2RH1", "2Y03", "2Y04", "6H7J", "6H7M", "7DHI", "7DHR"]
LIGANDS = {"68H": "salbutamol", "5FW": "isoprenaline", "CAU": "carazolol"}
POLAR = {"N", "O"}


def read_fasta(path):
    lines = Path(path).read_text().splitlines()
    return "".join(line.strip() for line in lines if not line.startswith(">"))


def align_sequences(query, target):
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    alignment = aligner.align(query, target)[0]
    mapping = {}
    matches = 0
    for (query_start, query_end), (target_start, target_end) in zip(
        alignment.aligned[0], alignment.aligned[1]
    ):
        for query_index, target_index in zip(
            range(query_start, query_end), range(target_start, target_end)
        ):
            mapping[target_index + 1] = query_index + 1
            matches += query[query_index] == target[target_index]
    identity = matches / sum(end - start for start, end in alignment.aligned[0])
    return alignment, mapping, identity


def entity_sequence(data, entity_id):
    index = data["_entity.id"].index(str(entity_id))
    return data["_entity_poly.pdbx_seq_one_letter_code_can"][index].replace("\n", "")


def receptor_entity(data):
    for entity_id, description in zip(data["_entity.id"], data["_entity.pdbx_description"]):
        if "adrenergic receptor" in description.lower():
            return int(entity_id)
    raise ValueError("No receptor entity")


def atom_table(data):
    columns = [
        "group_PDB",
        "label_comp_id",
        "label_asym_id",
        "auth_asym_id",
        "auth_seq_id",
        "label_seq_id",
        "label_atom_id",
        "label_alt_id",
        "Cartn_x",
        "Cartn_y",
        "Cartn_z",
        "occupancy",
        "B_iso_or_equiv",
        "type_symbol",
        "pdbx_PDB_model_num",
    ]
    table = pd.DataFrame({column: data[f"_atom_site.{column}"] for column in columns})
    for column in ["Cartn_x", "Cartn_y", "Cartn_z", "occupancy", "B_iso_or_equiv"]:
        table[column] = pd.to_numeric(table[column], errors="coerce")
    table = table[(table["pdbx_PDB_model_num"] == "1") & (table["label_alt_id"].isin([".", "A"]))]
    table["coordinates"] = list(map(tuple, table[["Cartn_x", "Cartn_y", "Cartn_z"]].to_numpy()))
    return table


def kabsch(moving, reference):
    moving_center = moving.mean(axis=0)
    reference_center = reference.mean(axis=0)
    covariance = (moving - moving_center).T @ (reference - reference_center)
    left, _, right = np.linalg.svd(covariance)
    correction = np.eye(3)
    correction[2, 2] = np.sign(np.linalg.det(left @ right))
    rotation = left @ correction @ right
    return rotation, moving_center, reference_center


def rmsd_and_displacement(first, second, common):
    moving = np.array([first[position] for position in common])
    reference = np.array([second[position] for position in common])
    rotation, moving_center, reference_center = kabsch(moving, reference)
    fitted = (moving - moving_center) @ rotation + reference_center
    displacement = np.linalg.norm(fitted - reference, axis=1)
    return {
        "n_residues": len(common),
        "ca_rmsd_angstrom": float(np.sqrt(np.mean(displacement**2))),
        "ca_median_displacement_angstrom": float(np.median(displacement)),
    }


human_adrb2 = read_fasta(DATA / "uniprot/P07550.fasta")
human_adrb1 = read_fasta(DATA / "uniprot/P08588.fasta")
_, _, human_beta_identity = align_sequences(human_adrb2, human_adrb1)
cache = {}
contact_rows = []
summary_rows = []

for structure in STRUCTURES:
    data = MMCIF2Dict(DATA / "structures" / f"{structure}.cif")
    entity_id = receptor_entity(data)
    sequence = entity_sequence(data, entity_id)
    alignment, position_map, identity_to_adrb2 = align_sequences(sequence, human_adrb2)
    cache[structure] = {
        "data": data,
        "entity_id": entity_id,
        "sequence": sequence,
        "position_map": position_map,
        "identity_to_human_adrb2": identity_to_adrb2,
    }
    receptor_labels = sorted(
        asym
        for asym, entity in zip(data["_struct_asym.id"], data["_struct_asym.entity_id"])
        if int(entity) == entity_id
    )
    receptor_chain = receptor_labels[0]
    table = atom_table(data)
    receptor = table[(table["label_asym_id"] == receptor_chain) & (table["group_PDB"] == "ATOM")]
    receptor_ca = {
        int(row.label_seq_id): row.coordinates
        for row in receptor[receptor["label_atom_id"] == "CA"].itertuples()
    }
    cache[structure]["receptor_ca"] = receptor_ca
    inverse_map = {label_position: human_position for human_position, label_position in position_map.items()}
    cache[structure]["receptor_ca_by_adrb2"] = {
        inverse_map[label_position]: coordinates
        for label_position, coordinates in receptor_ca.items()
        if label_position in inverse_map
    }
    summary = {
        "pdb_id": structure,
        "title": data["_struct.title"][0],
        "receptor": "ADRB2" if "beta-2" in data["_entity.pdbx_description"][entity_id - 1].lower() else "ADRB1",
        "species": data.get("_entity_src_gen.pdbx_gene_src_scientific_name", ["unknown"])[entity_id - 1],
        "resolution_angstrom": (data.get("_refine.ls_d_res_high", [None])[0] if data.get("_refine.ls_d_res_high", ["."])[0] != "." else data.get("_em_3d_reconstruction.resolution", [None])[0]),
        "receptor_chain": receptor_chain,
        "receptor_sequence_identity_to_human_ADRB2": identity_to_adrb2,
        "receptor_sequence_length": len(sequence),
    }
    ligand_candidates = table[
        (table["group_PDB"] == "HETATM")
        & table["label_comp_id"].isin(LIGANDS)
        & ~table["label_asym_id"].isin(receptor_labels)
    ]
    if ligand_candidates.empty:
        summary_rows.append(summary)
        continue
    receptor_reference = np.vstack(receptor[receptor["type_symbol"] != "H"]["coordinates"])
    ligand_instance_distances = {}
    for ligand_chain, ligand_instance in ligand_candidates.groupby("label_asym_id"):
        ligand_instance_xyz = np.vstack(ligand_instance[ligand_instance["type_symbol"] != "H"]["coordinates"])
        ligand_instance_distances[ligand_chain] = np.linalg.norm(
            ligand_instance_xyz[:, None, :] - receptor_reference[None, :, :], axis=2
        ).min()
    ligand_chain = min(ligand_instance_distances, key=ligand_instance_distances.get)
    ligand_rows = ligand_candidates[ligand_candidates["label_asym_id"] == ligand_chain]
    summary["ligand_chain"] = ligand_chain
    ligand_comp = ligand_rows["label_comp_id"].iloc[0]
    ligand_name = LIGANDS[ligand_comp]
    ligand = ligand_rows[ligand_rows["type_symbol"] != "H"]
    ligand_xyz = np.vstack(ligand["coordinates"])
    receptor_heavy = receptor[receptor["type_symbol"] != "H"]
    receptor_xyz = np.vstack(receptor_heavy["coordinates"])
    distances = np.linalg.norm(ligand_xyz[:, None, :] - receptor_xyz[None, :, :], axis=2)
    ligand_atom_contacts = distances.min(axis=1) <= 4.0
    ligand_atom_polar_contacts = np.zeros(len(ligand), dtype=bool)
    for ligand_index, ligand_row in enumerate(ligand.itertuples()):
        polar_mask = (ligand_row.type_symbol in POLAR) & receptor_heavy["type_symbol"].isin(POLAR).to_numpy()
        if polar_mask.any():
            ligand_atom_polar_contacts[ligand_index] = distances[ligand_index, polar_mask].min() <= 3.6
    nearest_receptor = distances.min(axis=0)
    contacted_receptor = receptor_heavy[nearest_receptor <= 4.0].copy()
    contacted_receptor["distance_to_ligand_angstrom"] = nearest_receptor[nearest_receptor <= 4.0]
    contacted_receptor["uniprot_position"] = contacted_receptor["label_seq_id"].astype(int).map(inverse_map)
    contacted_receptor["pdb_label_seq_id"] = contacted_receptor["label_seq_id"].astype(int)
    contacted_receptor["pdb_auth_seq_id"] = contacted_receptor["auth_seq_id"]
    contacted_receptor["pdb_id"] = structure
    contacted_receptor["ligand"] = ligand_name
    for residue_id, residue in contacted_receptor.groupby(["label_asym_id", "auth_seq_id"]):
        representative = residue.loc[residue["distance_to_ligand_angstrom"].idxmin()]
        contact_rows.append(
            {
                "pdb_id": structure,
                "receptor": summary["receptor"],
                "ligand": ligand_name,
                "receptor_chain": residue_id[0],
                "pdb_auth_seq_id": residue_id[1],
                "residue": representative["label_comp_id"],
                "human_ADRB2_position": representative["uniprot_position"],
                "minimum_distance_angstrom": representative["distance_to_ligand_angstrom"],
            }
        )
    polar_pairs = []
    for ligand_row in ligand.itertuples():
        if ligand_row.type_symbol not in POLAR:
            continue
        polar_receptor = receptor_heavy[receptor_heavy["type_symbol"].isin(POLAR)]
        for receptor_row in polar_receptor.itertuples():
            distance = np.linalg.norm(np.asarray(ligand_row.coordinates) - np.asarray(receptor_row.coordinates))
            if distance <= 3.6:
                polar_pairs.append(
                    {
                        "pdb_id": structure,
                        "ligand": ligand_name,
                        "ligand_atom": ligand_row.label_atom_id,
                        "receptor_residue": f"{receptor_row.label_comp_id}{receptor_row.auth_seq_id}",
                        "receptor_atom": receptor_row.label_atom_id,
                        "distance_angstrom": float(distance),
                    }
                )
    pd.DataFrame(polar_pairs).to_csv(OUT / f"{structure}_polar_contacts.tsv", sep="\t", index=False)
    summary.update(
        {
            "ligand": ligand_name,
            "ligand_component_id": ligand_comp,
            "ligand_heavy_atoms": len(ligand),
            "ligand_atoms_with_receptor_contact_4A": int(ligand_atom_contacts.sum()),
            "ligand_atoms_with_polar_contact_3_6A": int(ligand_atom_polar_contacts.sum()),
            "receptor_residues_with_contact_4A": int(contacted_receptor[["label_asym_id", "auth_seq_id"]].drop_duplicates().shape[0]),
            "minimum_ligand_receptor_distance_angstrom": float(distances.min()),
            "mean_ligand_atom_nearest_receptor_distance_angstrom": float(distances.min(axis=1).mean()),
            "ligand_mean_bfactor": float(ligand["B_iso_or_equiv"].mean()),
            "ligand_mean_occupancy": float(ligand["occupancy"].mean()),
        }
    )
    summary_rows.append(summary)


interface_rows = []
for structure in ["7DHI", "7DHR"]:
    data = cache[structure]["data"]
    entity_id = cache[structure]["entity_id"]
    receptor_chain = "E"
    receptor_label = receptor_chain
    table = atom_table(data)
    receptor_atoms = table[(table["label_asym_id"] == receptor_label) & (table["group_PDB"] == "ATOM") & (table["type_symbol"] != "H")]
    galpha_label = next(
        asym
        for asym, entity in zip(data["_struct_asym.id"], data["_struct_asym.entity_id"])
        if "G(s) subunit alpha" in data["_entity.pdbx_description"][int(entity) - 1]
    )
    galpha_atoms = table[(table["label_asym_id"] == galpha_label) & (table["group_PDB"] == "ATOM") & (table["type_symbol"] != "H")]
    distances = np.linalg.norm(
        np.vstack(receptor_atoms["coordinates"])[:, None, :]
        - np.vstack(galpha_atoms["coordinates"])[None, :, :],
        axis=2,
    )
    receptor_mask = distances.min(axis=1) <= 4.0
    galpha_mask = distances.min(axis=0) <= 4.0
    receptor_contact_residues = receptor_atoms[receptor_mask][["auth_asym_id", "auth_seq_id"]].drop_duplicates().shape[0]
    galpha_contact_residues = galpha_atoms[galpha_mask][["auth_asym_id", "auth_seq_id"]].drop_duplicates().shape[0]
    parser = MMCIFParser(QUIET=True)
    pdb_structure = parser.get_structure(structure, str(DATA / "structures" / f"{structure}.cif"))
    model = pdb_structure[0]
    auth_receptor_chain = receptor_atoms["auth_asym_id"].iloc[0]
    auth_galpha_chain = galpha_atoms["auth_asym_id"].iloc[0]
    receptor_sasa_structure = Structure.Structure("receptor")
    receptor_sasa_model = Model.Model(0)
    receptor_sasa_structure.add(receptor_sasa_model)
    receptor_sasa_model.add(model[auth_receptor_chain].copy())
    galpha_sasa_structure = Structure.Structure("galpha")
    galpha_sasa_model = Model.Model(0)
    galpha_sasa_structure.add(galpha_sasa_model)
    galpha_sasa_model.add(model[auth_galpha_chain].copy())
    complex_sasa_structure = Structure.Structure("complex")
    complex_sasa_model = Model.Model(0)
    complex_sasa_structure.add(complex_sasa_model)
    complex_sasa_model.add(model[auth_receptor_chain].copy())
    complex_sasa_model.add(model[auth_galpha_chain].copy())
    ShrakeRupley().compute(receptor_sasa_structure[0])
    ShrakeRupley().compute(galpha_sasa_structure[0])
    ShrakeRupley().compute(complex_sasa_structure[0])
    receptor_sasa = sum(atom.sasa for atom in receptor_sasa_structure.get_atoms())
    galpha_sasa = sum(atom.sasa for atom in galpha_sasa_structure.get_atoms())
    complex_sasa = sum(atom.sasa for atom in complex_sasa_structure.get_atoms())
    interface_rows.append(
        {
            "pdb_id": structure,
            "receptor_Galpha_atom_pairs_within_4A": int((distances <= 4.0).sum()),
            "receptor_interface_residues": int(receptor_contact_residues),
            "Galpha_interface_residues": int(galpha_contact_residues),
            "estimated_interface_area_angstrom2": float((receptor_sasa + galpha_sasa - complex_sasa) / 2),
        }
    )
pd.DataFrame(interface_rows).to_csv(OUT / "Gs_interface_contacts.tsv", sep="\t", index=False)

pd.DataFrame(summary_rows).to_csv(OUT / "structure_summary.tsv", sep="\t", index=False)
pd.DataFrame(contact_rows).to_csv(OUT / "ligand_receptor_contacts.tsv", sep="\t", index=False)

comparison_pairs = [
    ("7DHI", "7DHR", "ADRB2_salbutamol_vs_isoprenaline"),
    ("6H7M", "6H7J", "ADRB1_salbutamol_vs_isoprenaline"),
    ("7DHI", "2RH1", "ADRB2_salbutamol_active_vs_carazolol_inactive"),
]
tm_ranges = [(34, 64), (74, 97), (107, 137), (151, 173), (200, 229), (267, 298), (305, 328), (335, 354)]
tm_positions = [position for start, end in tm_ranges for position in range(start, end + 1)]
comparison_rows = []
for first_id, second_id, label in comparison_pairs:
    first = cache[first_id]["receptor_ca_by_adrb2"]
    second = cache[second_id]["receptor_ca_by_adrb2"]
    common = sorted(set(first) & set(second) & set(tm_positions))
    result = rmsd_and_displacement(first, second, common)
    result["comparison"] = label
    result["first_pdb_id"] = first_id
    result["second_pdb_id"] = second_id
    tm6_common = sorted(set(first) & set(second) & set(range(267, 299)))
    tm6_result = rmsd_and_displacement(first, second, tm6_common)
    result["tm6_ca_rmsd_angstrom"] = tm6_result["ca_rmsd_angstrom"]
    result["tm6_n_residues"] = tm6_result["n_residues"]
    comparison_rows.append(result)
pd.DataFrame(comparison_rows).to_csv(OUT / "receptor_conformation_comparisons.tsv", sep="\t", index=False)

result = {
    "human_ADRB2_ADRB1_sequence_identity": human_beta_identity,
    "human_ADRB2_length": len(human_adrb2),
    "human_ADRB1_length": len(human_adrb1),
    "structure_summary": summary_rows,
    "conformation_comparisons": comparison_rows,
}
(OUT / "structure_analysis.json").write_text(json.dumps(result, indent=2))
print(pd.DataFrame(summary_rows).to_string(index=False))
print("\nHuman ADRB2-ADRB1 identity:", human_beta_identity)
print(pd.DataFrame(comparison_rows).to_string(index=False))
print("\nContacts:")
print(pd.DataFrame(contact_rows).to_string(index=False))
