#!/usr/bin/env python3
"""Independent coordinate and sequence analysis of PDB 7W80."""
from pathlib import Path
import json
import hashlib
import numpy as np
import pandas as pd
import gemmi
from Bio import SeqIO

ROOT = Path("/app")
OUT = ROOT / "analysis"
STRUCT = ROOT / "data/structure"
path = STRUCT / "7W80.cif"
doc = gemmi.cif.read(str(path))
block = doc.sole_block()
st = gemmi.read_structure(str(path))
st.setup_entities()
model = st[0]

ligand_residues = [r for ch in model for r in ch if r.name == "72Q"]
assert len(ligand_residues) == 1
lig = ligand_residues[0]
lig_atoms = {a.name: np.array([a.pos.x, a.pos.y, a.pos.z]) for a in lig}

contacts = []
for ch in model:
    for r in ch:
        if r.name in ("72Q", "HOH"):
            continue
        for a in r:
            if a.element.name == "H":
                continue
            p = np.array([a.pos.x, a.pos.y, a.pos.z])
            distances = [(float(np.linalg.norm(p - xyz)), atom_name)
                         for atom_name, xyz in lig_atoms.items()]
            distance, ligand_atom = min(distances)
            if distance <= 4.5:
                contacts.append({
                    "protein_chain": ch.name,
                    "protein_resseq": r.seqid.num,
                    "protein_resname": r.name,
                    "protein_atom": a.name,
                    "ligand_atom": ligand_atom,
                    "distance_A": distance,
                    "protein_B_iso": a.b_iso,
                })
contacts = sorted(contacts, key=lambda x: x["distance_A"])
contact_df = pd.DataFrame(contacts)
contact_df.to_csv(OUT / "7W80_pocket_atom_contacts.csv", index=False)

residue_rows = []
for (chain, resseq, resname), group in contact_df.groupby(
        ["protein_chain", "protein_resseq", "protein_resname"], sort=False):
        closest = group.sort_values("distance_A").iloc[0]
        residue_rows.append({
            "chain": chain, "resseq": int(resseq), "resname": resname,
            "closest_atom": closest.protein_atom,
            "closest_ligand_atom": closest.ligand_atom,
            "min_distance_A": float(closest.distance_A),
            "n_atom_pairs_within_4.5A": len(group),
        })
residues = pd.DataFrame(residue_rows).sort_values("resseq")
residues.to_csv(OUT / "7W80_pocket_residues.csv", index=False)

# Confirm source species and ligand identity from the coordinate record itself.
entity_src = block.get_mmcif_category("_entity_src_gen.")
struct_ref = block.get_mmcif_category("_struct_ref.")
chem_comp = block.get_mmcif_category("_chem_comp.")
entry_json = json.loads((STRUCT / "7W80_entry.json").read_text())
nonpoly_json = json.loads(
    (STRUCT / "7W80_nonpolymer_entity_7W80_3.json").read_text())

idx72 = chem_comp["id"].index("72Q")
idx_epas1 = struct_ref["db_code"].index("EPAS1_MOUSE")

# Map contact positions to human sequence. In this construct the author
# numbering is the UniProt numbering (struct_ref_seq db/auth align both start
# at residue 3); the first 361 residues have no indel in the alignment.
records = {}
for accession in ("Q99814", "P97481"):
    record = next(SeqIO.parse(STRUCT / f"{accession}.fasta", "fasta"))
    records[accession] = (record.description, str(record.seq))
human_desc, human = records["Q99814"]
mouse_desc, mouse = records["P97481"]
for row in residue_rows:
    pos = row["resseq"]
    row.update({
        "human_EPAS1_residue": human[pos - 1],
        "mouse_EPAS1_residue": mouse[pos - 1],
        "human_mouse_identical": human[pos - 1] == mouse[pos - 1],
    })
residues = pd.DataFrame(residue_rows)
residues.to_csv(OUT / "7W80_pocket_residues.csv", index=False)

# Local and global displacement-parameter comparisons are descriptive only.
protein_b = [a.b_iso for ch in model for r in ch
             if gemmi.find_tabulated_residue(r.name).is_amino_acid()
             for a in r if a.element.name != "H"]
ligand_b = [a.b_iso for a in lig]
contact_residue_keys = set(zip(contact_df.protein_chain,
                               contact_df.protein_resseq,
                               contact_df.protein_resname))
local_b = [a.b_iso for ch in model for r in ch
           if (ch.name, r.seqid.num, r.name) in contact_residue_keys
           for a in r if a.element.name != "H"]

summary = {
    "coordinate_file": str(path),
    "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
    "entry_title": entry_json["struct"]["title"],
    "experimental_method": entry_json["exptl"][0]["method"],
    "resolution_A": entry_json["refine"][0]["ls_d_res_high"],
    "R_work": entry_json["refine"][0]["ls_R_factor_R_work"],
    "R_free": entry_json["refine"][0]["ls_R_factor_R_free"],
    "HIF2A_source_scientific_name": entity_src["pdbx_gene_src_scientific_name"][idx_epas1],
    "HIF2A_source_taxonomy_id": entity_src["pdbx_gene_src_ncbi_taxonomy_id"][idx_epas1],
    "HIF2A_struct_ref_accession": struct_ref["pdbx_db_accession"][idx_epas1],
    "HIF2A_struct_ref_name": struct_ref["db_code"][idx_epas1],
    "ligand_component_id": "72Q",
    "ligand_name": chem_comp["name"][idx72],
    "ligand_synonym": chem_comp["pdbx_synonyms"][idx72],
    "ligand_formula": chem_comp["formula"][idx72],
    "ligand_heavy_atom_count": len(lig),
    "ligand_altlocs": sorted({a.altloc for a in lig}),
    "ligand_min_occupancy": min(a.occ for a in lig),
    "ligand_max_occupancy": max(a.occ for a in lig),
    "ligand_mean_B_iso": float(np.mean(ligand_b)),
    "protein_mean_B_iso": float(np.mean(protein_b)),
    "pocket_residue_mean_B_iso": float(np.mean(local_b)),
    "n_polymer_residues_within_4.5A": len(residues),
    "n_HIF2A_residues_within_4.5A": int((residues.chain == "B").sum()),
    "n_ARNT_residues_within_4.5A": int((residues.chain == "A").sum()),
    "n_protein_atoms_with_closest_contact_within_4.5A": len(contact_df),
    "n_protein_atoms_with_closest_contact_within_4.0A": int((contact_df.distance_A <= 4.0).sum()),
    "n_protein_atoms_with_closest_contact_within_3.5A": int((contact_df.distance_A <= 3.5).sum()),
    "n_human_mouse_identical_pocket_residues": int(residues.human_mouse_identical.sum()),
    "human_pocket_residues": "".join(residues.human_EPAS1_residue.tolist()),
    "human_sequence_description": human_desc,
    "mouse_sequence_description": mouse_desc,
    "human_length": len(human),
    "mouse_length": len(mouse),
    "identity_first_361_residues": int(sum(human[i] == mouse[i] for i in range(361))),
    "closest_contacts": contacts[:12],
    "His293_ND1_to_ligand_O1_A": next(
        c["distance_A"] for c in contacts
        if c["protein_resseq"] == 293 and c["protein_atom"] == "ND1"
        and c["ligand_atom"] == "O1"),
    "Gly323_CA_to_ligand_O2_A": next(
        c["distance_A"] for c in contacts
        if c["protein_resseq"] == 323 and c["protein_atom"] == "CA"
        and c["ligand_atom"] == "O2"),
}
(OUT / "structure_results.json").write_text(json.dumps(summary, indent=2))

print(json.dumps(summary, indent=2))
print("\nPocket residues")
print(residues.to_string(index=False))
