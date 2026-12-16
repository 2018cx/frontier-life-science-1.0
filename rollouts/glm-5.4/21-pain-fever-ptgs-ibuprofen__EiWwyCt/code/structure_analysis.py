"""Measure ibuprofen contacts in deposited COX coordinates (no docking)."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

ROOT = Path("/app")
OUT = ROOT / "analysis/tables"
OUT.mkdir(parents=True, exist_ok=True)
ENTRIES = {"1eqg": "ovine PTGS1", "4ph9": "mouse PTGS2", "4rs0": "mouse H90W PTGS2"}


def load_atoms(entry):
    cif = MMCIF2Dict(str(ROOT / f"data/raw/{entry}.cif"))
    fields = [
        "group_PDB", "label_atom_id", "label_alt_id", "label_comp_id",
        "label_asym_id", "auth_asym_id", "auth_seq_id", "label_seq_id",
        "Cartn_x", "Cartn_y", "Cartn_z", "pdbx_PDB_model_num", "type_symbol",
    ]
    data = {f: np.asarray(cif["_atom_site." + f], dtype=object) for f in fields}
    model = np.asarray(cif["_atom_site.pdbx_PDB_model_num"], dtype=int)
    rows = []
    for i in np.flatnonzero(model == 1):
        row = {f: data[f][i] for f in fields}
        row["xyz"] = np.array([float(row[f]) for f in ["Cartn_x", "Cartn_y", "Cartn_z"]])
        rows.append(row)
    meta = {k: cif.get(k, [None])[0] for k in [
        "_struct.title", "_refine.ls_d_res_high", "_refine.ls_R_factor_R_free",
        "_refine.ls_R_factor_R_work", "_citation.title",
    ]}
    return rows, meta


def residue_key(atom):
    return (atom["auth_asym_id"], int(atom["auth_seq_id"]), atom["label_comp_id"])


def analyze(entry, label):
    atoms, meta = load_atoms(entry)
    ligands = [a for a in atoms if a["label_comp_id"] == "IBP"]
    protein = [a for a in atoms if a["group_PDB"] == "ATOM"]
    pxyz = np.array([a["xyz"] for a in protein])
    records, polar = [], []
    for lig_chain in sorted(set(a["label_asym_id"] for a in ligands)):
        lig = [a for a in ligands if a["label_asym_id"] == lig_chain]
        lxyz = np.array([a["xyz"] for a in lig])
        distances = np.linalg.norm(lxyz[:, None, :] - pxyz[None, :, :], axis=2)
        grouped = {}
        for j, p in enumerate(protein):
            grouped.setdefault(residue_key(p), []).append(j)
        for key, indices in grouped.items():
            sub = distances[:, indices]
            minimum = float(sub.min())
            if minimum <= 4.0:
                li, pj = np.unravel_index(np.argmin(sub), sub.shape)
                pa = protein[indices[pj]]
                records.append({
                    "entry": entry.upper(), "isoform": label, "ligand_chain": lig_chain,
                    "protein_chain": key[0], "auth_seq_id": key[1], "residue": key[2],
                    "min_heavy_atom_distance_A": round(minimum, 3),
                    "ibp_atom": lig[li]["label_atom_id"], "protein_atom": pa["label_atom_id"],
                    "pairs_within_4A": int((sub <= 4.0).sum()),
                    "resolution_A": meta["_refine.ls_d_res_high"],
                })
                for li, la in enumerate(lig):
                    if la["type_symbol"] != "O":
                        continue
                    for pj, pa in enumerate(protein):
                        if pa["type_symbol"] not in {"N", "O"}:
                            continue
                        d = float(distances[li, pj])
                        if d <= 3.5:
                            polar.append({
                                "entry": entry.upper(),
                                "isoform": label, "ligand_chain": lig_chain,
                                "residue": residue_key(pa)[2], "auth_seq_id": residue_key(pa)[1],
                                "ibp_atom": la["label_atom_id"], "protein_atom": pa["label_atom_id"],
                                "distance_A": round(d, 3),
                                "criterion": "ligand O to protein N/O <=3.5 A; angle not assessed",
                            })
    table = pd.DataFrame(records).sort_values(
        ["ligand_chain", "min_heavy_atom_distance_A"]).reset_index(drop=True)
    table.to_csv(OUT / f"{entry}_ibp_contacts.csv", index=False)
    return table, pd.DataFrame(polar).drop_duplicates(), meta, len(
        set(a["label_asym_id"] for a in ligands))


def main():
    contacts, polars, summaries = [], [], []
    for entry, label in ENTRIES.items():
        table, polar, meta, nlig = analyze(entry, label)
        contacts.append(table)
        if not polar.empty:
            polars.append(polar)
        summaries.append({
            "entry": entry.upper(), "isoform": label,
            "title": meta["_struct.title"], "resolution_A": meta["_refine.ls_d_res_high"],
            "R_free": meta["_refine.ls_R_factor_R_free"],
            "ibp_copies_model_1": nlig,
            "contact_residues_all_copies": "; ".join(
                f"{k[0]}:{k[1]}:{k[2]}" for k in table[
                    ["protein_chain", "auth_seq_id", "residue"]
                ].drop_duplicates().itertuples(index=False, name=None)),
        })
    pd.concat(contacts, ignore_index=True).to_csv(OUT / "ibp_contacts_all.csv", index=False)
    if polars:
        pd.concat(polars, ignore_index=True).to_csv(OUT / "ibp_polar_contacts.csv", index=False)
    summary = pd.DataFrame(summaries)
    summary.to_csv(OUT / "structure_summary.csv", index=False)
    print(summary.to_string(index=False))
    for entry in ENTRIES:
        table = pd.read_csv(OUT / f"{entry}_ibp_contacts.csv")
        print(f"\n{entry}: residues within 4 A of IBP")
        print(table[["ligand_chain", "protein_chain", "auth_seq_id", "residue",
                     "min_heavy_atom_distance_A", "ibp_atom", "protein_atom"]].to_string(index=False))


if __name__ == "__main__":
    main()
