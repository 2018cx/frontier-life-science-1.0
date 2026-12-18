#!/usr/bin/env python3
"""Recompute imatinib-ABL contacts and DFG geometry from local mmCIF files.

Inputs (downloaded earlier):
  /app/data/raw/1iep.cif  mouse ABL1 + STI
  /app/data/raw/2hyy.cif  human ABL1 + STI
  /app/data/raw/2gqg.cif  human ABL1 + dasatinib (active-state reference)
  /app/data/raw/2g2h.cif  human ABL1 src-like inactive reference
  /app/data/raw/uniprot_abl1.json
Outputs under /app/analysis/tables/.
"""
import json, math
from pathlib import Path
from collections import defaultdict
import numpy as np

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M", "PTR": "Y",
}

def parse_atoms(path):
    text = Path(path).read_text().splitlines()
    atoms = []
    for i, line in enumerate(text):
        if line.strip() == "loop_" and i + 1 < len(text) and text[i + 1].strip().startswith("_atom_site."):
            cols = []
            i += 1
            while text[i].startswith("_atom_site."):
                cols.append(text[i].strip())
                i += 1
            idx = {c: k for k, c in enumerate(cols)}
            def F(k):
                return "_atom_site." + k
            while i < len(text) and text[i].strip() and not text[i].startswith("#") and not text[i].startswith("loop_") and not text[i].startswith("_"):
                p = text[i].split()
                i += 1
                if len(p) < len(cols):
                    continue
                if p[idx[F("pdbx_PDB_model_num")]] not in ("1", "."):
                    continue
                alt = p[idx[F("label_alt_id")]]
                if alt not in (".", "?", "A"):
                    continue
                atoms.append({
                    "group": p[idx[F("group_PDB")]],
                    "el": p[idx[F("type_symbol")]],
                    "atom": p[idx[F("label_atom_id")]],
                    "resn": p[idx[F("label_comp_id")]],
                    "resi": int(float(p[idx[F("auth_seq_id")]])),
                    "x": float(p[idx[F("Cartn_x")]]),
                    "y": float(p[idx[F("Cartn_y")]]),
                    "z": float(p[idx[F("Cartn_z")]]),
                    "chain": p[idx[F("auth_asym_id")]],
                })
            break
    return atoms

def dist(a, b):
    return math.sqrt((a["x"] - b["x"]) ** 2 + (a["y"] - b["y"]) ** 2 + (a["z"] - b["z"]) ** 2)

def main():
    human = json.load(open("/app/data/raw/uniprot_abl1.json"))["sequence"]["value"]
    print("human ABL1 length", len(human))
    atoms = parse_atoms("/app/data/raw/1iep.cif")
    prot = [a for a in atoms if a["chain"] == "A" and a["group"] == "ATOM" and a["el"] != "H"]
    sti = [a for a in atoms if a["resn"] == "STI" and a["chain"] == "A" and a["el"] != "H"]
    print("1IEP chain A protein atoms", len(prot), "STI heavy", len(sti))
    contacts = {}
    for pa in prot:
        for sa in sti:
            d = dist(pa, sa)
            if d <= 4.0:
                key = (pa["resi"], pa["resn"])
                rec = contacts.setdefault(key, {"min": 99.0, "n": 0})
                rec["min"] = min(rec["min"], d)
                rec["n"] += 1
    print("residues <= 4 A", len(contacts))
    for (resi, resn), rec in sorted(contacts.items()):
        aa = AA3.get(resn, "?")
        human_aa = human[resi - 1] if 1 <= resi <= len(human) else "?"
        print(f"  {resi} {aa} human {human_aa} match {aa == human_aa} min {rec['min']:.2f}")

if __name__ == "__main__":
    main()
