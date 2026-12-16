#!/usr/bin/env python3
"""Measure ivacaftor contacts in non-F312del human CFTR structures."""
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

ROOT = Path("/app")
DATA = ROOT / "data"
OUT = ROOT / "analysis"
uniprot = json.loads((DATA / "P13569.json").read_text())
canonical = uniprot["sequence"]["value"]
metadata = json.loads((DATA / "pdb_metadata.json").read_text())
assert canonical[311] == "F"  # zero-based residue 312
assert uniprot["sequence"]["length"] == 1480


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def construct_description(pdb):
    seq = metadata[pdb]["polymer"][0]["entity_poly"][
        "pdbx_seq_one_letter_code_can"
    ].replace("\n", "").replace(" ", "")
    if pdb == "6O2P":
        assert len(seq) == 1489
        diffs = [(i + 1, canonical[i], seq[i])
                 for i in range(1480) if canonical[i] != seq[i]]
        assert diffs == [(1371, "E", "Q")]
        assert seq[1480:] == "SNSLEVLFQ"
        return "human CFTR E1371Q plus C-terminal SNSLEVLFQ; F312 present"
    if pdb == "8EIQ":
        assert len(seq) == 1479
        # F508del: sequence before 508 is unchanged, then aligns to canonical 509 onward.
        assert seq[:507] == canonical[:507]
        assert seq[507:1369] == canonical[508:1370]
        assert seq[1369] == "Q" and canonical[1370] == "E"
        return "human CFTR F508del/E1371Q; F312 present"
    raise ValueError(pdb)


records = []
summary = {}
for pdb in ["6O2P", "8EIQ"]:
    path = DATA / f"{pdb}.cif"
    model = MMCIFParser(QUIET=True).get_structure(pdb, path)[0]
    chain = model["A"]
    ligands = [r for r in chain if r.get_resname() == "VX7"]
    assert len(ligands) == 1
    ligand = ligands[0]
    ligand_atoms = [a for a in ligand if a.element != "H"]
    ligand_xyz = np.array([a.coord for a in ligand_atoms])
    cif = MMCIF2Dict(path)
    resolution = float(cif["_em_3d_reconstruction.resolution"][0])
    close = []
    for residue in chain:
        if residue.id[0] != " ":
            continue
        atoms = [a for a in residue if a.element != "H"]
        if not atoms:
            continue
        xyz = np.array([a.coord for a in atoms])
        distances = np.sqrt(((xyz[:, None, :] - ligand_xyz[None, :, :]) ** 2).sum(2))
        i, j = np.unravel_index(np.argmin(distances), distances.shape)
        distance = float(distances[i, j])
        if distance <= 8.0:
            row = {
                "pdb": pdb, "resolution_A": resolution,
                "construct": construct_description(pdb),
                "ligand": "VX7 (ivacaftor)", "chain": "A",
                "residue_number": residue.id[1], "residue_name": residue.get_resname(),
                "minimum_heavy_atom_distance_A": distance,
                "protein_atom": atoms[i].get_name(),
                "ligand_atom": ligand_atoms[j].get_name(),
                "sha256_cif": sha256(path),
            }
            records.append(row)
            if distance <= 4.0:
                close.append(row)
    f312 = [r for r in records if r["pdb"] == pdb and r["residue_number"] == 312]
    assert len(f312) == 1 and f312[0]["residue_name"] == "PHE"
    summary[pdb] = {
        "construct": construct_description(pdb),
        "resolution_A": resolution,
        "F312": f312[0],
        "protein_residues_with_any_heavy_atom_within_4A": len(close),
        "residues_within_4A": [f"{r['residue_name']}{r['residue_number']}" for r in close],
        "coordinate_file": str(path),
    }

contacts = pd.DataFrame(records).sort_values(
    ["pdb", "minimum_heavy_atom_distance_A"]
)
contacts.to_csv(OUT / "ivacaftor_contacts.csv", index=False)
(OUT / "structure_results.json").write_text(json.dumps(summary, indent=2))

sources = {
    "workbook": {
        "url": "https://df6sxcketz7bb.cloudfront.net/manuscripts/148000/148841/jci.insight.148841.sdd1.xlsx",
        "sha256": sha256(DATA / "jci.insight.148841.sdd1.xlsx"),
    },
    "UniProt_P13569": {
        "url": "https://rest.uniprot.org/uniprotkb/P13569.json",
        "sha256": sha256(DATA / "P13569.json"),
        "residue_312": canonical[311],
        "TM5_annotation": next(
            f["location"] for f in uniprot["features"]
            if f["type"] == "Transmembrane" and f["description"].endswith("Name=5")
        ),
    },
    "6O2P": {"url": "https://files.rcsb.org/download/6O2P.cif",
             "sha256": sha256(DATA / "6O2P.cif")},
    "8EIQ": {"url": "https://files.rcsb.org/download/8EIQ.cif",
             "sha256": sha256(DATA / "8EIQ.cif")},
}
query = {
    "query": {"type": "terminal", "service": "full_text",
              "parameters": {"value": "F312del"}},
    "return_type": "entry",
}
response = requests.post("https://search.rcsb.org/rcsbsearch/v2/query", json=query, timeout=30)
sources["RCSB_full_text_F312del"] = {
    "url": "https://search.rcsb.org/rcsbsearch/v2/query",
    "query": query, "http_status": response.status_code,
    "response": response.text,
    "interpretation": "HTTP 204 means no indexed entries matched this query" if response.status_code == 204 else "inspect response",
}
(OUT / "sources.json").write_text(json.dumps(sources, indent=2))
print(json.dumps({"structures": summary, "sources": sources}, indent=2))
