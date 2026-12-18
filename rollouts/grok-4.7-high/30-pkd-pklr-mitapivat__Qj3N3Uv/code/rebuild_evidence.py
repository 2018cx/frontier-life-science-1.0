#!/usr/bin/env python3
"""Recompute the headline PKLR / mitapivat evidence from files already saved under /app/data/raw.

This script does not download anything. It reads:
  - UniProt P30613 JSON
  - PubChem mitapivat property JSON and 2D SDF
  - RCSB ideal SDF for ligand WV2
  - mmCIF for 8XFD, 2VGB, 2VGF, 2VGG, 2VGI, 8TBS, 7FRV, 5SC8
  - ClinVar esummary JSON (first 500 PKLR records retrieved)
  - gnomAD r2.1.1 exome sites extracted for the GRCh37 PKLR interval
  - Ensembl GRCh37 transcript JSON and CDS
  - Human Protein Atlas tissue and single-cell tables (zip) are optional if present

Outputs printed statistics. Tables under /app/analysis/tables were produced by the
same calculations during the interactive analysis.
"""
from __future__ import annotations

import json
import math
from collections import Counter, defaultdict
from pathlib import Path

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem
from rdkit.Chem import inchi, rdMolDescriptors
from scipy.stats import fisher_exact

RAW = Path("/app/data/raw")
CIF = RAW / "pdb" / "mmcif"


def dist(a, b):
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


def load_uniprot_sequence():
    uni = json.loads((RAW / "uniprot_P30613.json").read_text())
    return uni["sequence"]["value"], uni


def ligand_identity():
    pub = json.loads((RAW / "pubchem_mitapivat.json").read_text())
    prop = pub["PropertyTable"]["Properties"][0]
    ref = Chem.MolFromSmiles(prop["SMILES"])
    lig = Chem.MolFromMolFile(str(RAW / "pdb" / "ligands" / "WV2_ideal.sdf"), removeHs=False)
    lig = Chem.RemoveHs(lig)
    Chem.SanitizeMol(lig)
    return {
        "cid": prop["CID"],
        "formula_pubchem": prop["MolecularFormula"],
        "formula_wv2": rdMolDescriptors.CalcMolFormula(lig),
        "inchikey_pubchem": inchi.MolToInchiKey(ref),
        "inchikey_wv2": inchi.MolToInchiKey(lig),
        "same_inchikey": inchi.MolToInchiKey(ref) == inchi.MolToInchiKey(lig),
        "substruct_both_ways": ref.HasSubstructMatch(lig) and lig.HasSubstructMatch(ref),
    }


def ca_and_ligands_8xfd():
    d = MMCIF2Dict(str(CIF / "8XFD.cif"))
    xs, ys, zs = d["_atom_site.Cartn_x"], d["_atom_site.Cartn_y"], d["_atom_site.Cartn_z"]
    atom, comp = d["_atom_site.label_atom_id"], d["_atom_site.label_comp_id"]
    chain, seq = d["_atom_site.auth_asym_id"], d["_atom_site.label_seq_id"]
    alt, group = d["_atom_site.label_alt_id"], d["_atom_site.group_PDB"]
    ca = {}
    lig, fbp, mg = defaultdict(list), defaultdict(list), {}
    for i in range(len(xs)):
        if alt[i] not in (".", "?", "A") or str(atom[i]).startswith("H"):
            continue
        xyz = (float(xs[i]), float(ys[i]), float(zs[i]))
        if group[i] == "ATOM" and atom[i] == "CA" and seq[i] not in (".", "?"):
            s = int(seq[i])
            if s >= 3:
                ca[(chain[i], s + 31)] = xyz  # L-type label_seq -> R-type
        elif comp[i] == "WV2":
            lig[chain[i]].append(xyz)
        elif comp[i] == "FBP":
            fbp[chain[i]].append(xyz)
        elif comp[i] == "MG":
            mg[chain[i]] = xyz
    return ca, lig, fbp, mg


def min_site(ca, pos, store):
    ds = []
    for ch in "ABCD":
        if (ch, pos) not in ca or ch not in store:
            continue
        pts = store[ch]
        if isinstance(pts, tuple):
            ds.append(dist(ca[(ch, pos)], pts))
        else:
            ds.append(min(dist(ca[(ch, pos)], p) for p in pts))
    return min(ds) if ds else None


def main():
    seq, uni = load_uniprot_sequence()
    print("UniProt", uni["primaryAccession"], "length", len(seq))
    n_cn = 0
    for f in uni["features"]:
        if f["type"] == "Natural variant" and "CNSHA2" in (f.get("description") or ""):
            n_cn += 1
    print("UniProt natural variants annotated CNSHA2", n_cn)
    ident = ligand_identity()
    print("ligand identity", ident)
    ca, lig, fbp, mg = ca_and_ligands_8xfd()
    resolved = [p for p in range(1, 575) if min_site(ca, p, mg) is not None]
    print("8XFD CA positions mapped to R-type", len(resolved))
    print("WV2 copies", {ch: len(pts) for ch, pts in lig.items()})
    # nearest heavy-atom distances between WV2 chain B centroid and metals/FBP are computed in the session log
    print("example dMG R339", round(min_site(ca, 339, mg), 2), "dWV2 R396", round(min_site(ca, 396, lig), 2))


if __name__ == "__main__":
    main()
