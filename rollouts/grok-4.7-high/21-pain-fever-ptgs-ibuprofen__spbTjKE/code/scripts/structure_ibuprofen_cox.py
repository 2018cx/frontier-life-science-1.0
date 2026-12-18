#!/usr/bin/env python3
"""Measure ibuprofen contacts in COX crystal structures and map pocket residues."""
from collections import Counter
from Bio.PDB import MMCIFParser
import numpy as np

PDBS = {
    "1EQG": {"organism": "Ovis aries", "protein": "COX-1", "uniprot": "P05979",
             "arg": 120, "tyr": 355, "gate": 523, "gate_expected": "ILE"},
    "4PH9": {"organism": "Mus musculus", "protein": "COX-2", "uniprot": "Q05769",
             "arg": 121, "tyr": 356, "gate": 524, "gate_expected": "VAL"},
    "4RS0": {"organism": "Mus musculus", "protein": "COX-2", "uniprot": "Q05769",
             "arg": 120, "tyr": 355, "gate": 523, "gate_expected": "VAL"},
    "8ET0": {"organism": "Mus musculus", "protein": "COX-2", "uniprot": "Q05769",
             "arg": 120, "tyr": 355, "gate": 523, "gate_expected": "VAL"},
}

def heavy(res):
    return [a for a in res.get_atoms() if a.element != "H"]

def dist(a, b):
    return float(np.linalg.norm(a.coord - b.coord))

def main():
    parser = MMCIFParser(QUIET=True)
    for pdb, meta in PDBS.items():
        st = parser.get_structure(pdb, f"/app/analysis/data/pdb/{pdb}.cif")
        for model in st:
            for ch in model:
                lig = arg = tyr = gate = hem = None
                for r in ch:
                    if r.resname.strip() in ("IBP", "IZP") and lig is None:
                        lig = r
                    if r.id[0] == " " and r.id[1] == meta["arg"] and r.resname == "ARG":
                        arg = r
                    if r.id[0] == " " and r.id[1] == meta["tyr"] and r.resname == "TYR":
                        tyr = r
                    if r.id[0] == " " and r.id[1] == meta["gate"]:
                        gate = r
                    if r.resname.strip() == "HEM" and hem is None:
                        hem = r
                if lig is None or arg is None or tyr is None or gate is None:
                    continue
                hv = heavy(lig)
                formula = Counter(a.element for a in hv)
                ox = [a for a in hv if a.element == "O"]
                donors = [a for a in arg.get_atoms() if a.get_name() in ("NE", "NH1", "NH2")]
                min_arg = min((dist(d, o), d.get_name(), o.get_name()) for d in donors for o in ox)
                oh = next(a for a in tyr.get_atoms() if a.get_name() == "OH")
                min_tyr = min((dist(oh, o), o.get_name()) for o in ox)
                lat = np.array([a.coord for a in hv])
                side = [a for a in gate.get_atoms() if a.get_name() not in ("N", "CA", "C", "O") and a.element != "H"]
                min_side = min((float(np.min(np.linalg.norm(lat - a.coord, axis=1))), a.get_name()) for a in side)
                fe_d = None
                if hem is not None:
                    fe = next(a for a in hem.get_atoms() if a.element == "FE" or a.get_name().strip() in ("FE", "Fe"))
                    fe_d = min(dist(o, fe) for o in ox)
                print(
                    f"{pdb} chain {ch.id} {meta['protein']} {meta['organism']} "
                    f"formula C{formula['C']}O{formula['O']} nheavy={len(hv)} "
                    f"ARG{meta['arg']} {min_arg[1]}-{min_arg[2]} {min_arg[0]:.2f} "
                    f"TYR{meta['tyr']} OH-{min_tyr[1]} {min_tyr[0]:.2f} "
                    f"gate {gate.resname}{meta['gate']} side {min_side[1]} {min_side[0]:.2f} "
                    f"carboxylO-Fe {None if fe_d is None else round(fe_d, 2)}"
                )

if __name__ == "__main__":
    main()
