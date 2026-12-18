#!/usr/bin/env python3
"""Map cytokine and antibody contacts onto IL-4R alpha (P24394)."""
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser, NeighborSearch, is_aa

PDB_DIR = Path("/app/analysis/data/pdb")
OUT = Path("/app/analysis/results")
OUT.mkdir(parents=True, exist_ok=True)

# structures of interest and chain roles (auth/asym ids from mmCIF struct_asym)
# We use BioPython chain ids which are author chain ids by default for MMCIFParser.
STRUCTURES = {
    "1IAR": {
        "desc": "IL-4 / IL-4R alpha binary complex",
        "resolution": 2.3,
        "il4r": "B",
        "partners": {"A": "IL4"},
    },
    "3BPL": {
        "desc": "IL-4 / IL-4R alpha / common gamma ternary",
        "resolution": 2.93,
        "il4r": "B",
        "partners": {"A": "IL4", "C": "IL2RG"},
    },
    "3BPN": {
        "desc": "IL-4 / IL-4R alpha / IL-13R alpha1 ternary",
        "resolution": 3.02,
        "il4r": "B",
        "partners": {"A": "IL4", "C": "IL13RA1"},
    },
    "3BPO": {
        "desc": "IL-13 / IL-4R alpha / IL-13R alpha1 ternary",
        "resolution": 3.00,
        "il4r": "B",
        "partners": {"A": "IL13", "C": "IL13RA1"},
    },
    "5E4E": {
        "desc": "engineered IL-13 / IL-4R alpha / IL-13R alpha1",
        "resolution": 3.0,
        "il4r": "B",
        "partners": {"A": "IL13_engineered", "C": "IL13RA1"},
    },
    "6WGL": {
        "desc": "dupilumab Fab / IL-4R alpha",
        "resolution": 2.82,
        "il4r": "C",
        "partners": {"A": "dupilumab_heavy", "B": "dupilumab_light"},
    },
}

# Three-letter to one
AA = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "SEC": "U",
}

parser = MMCIFParser(QUIET=True)


def residue_key(res):
    # author residue number is res.id[1]; insertion code res.id[2]
    return (res.get_parent().id, res.id[1], res.id[2].strip() or "")


def atoms_of(res, heavy_only=True):
    out = []
    for a in res.get_atoms():
        if heavy_only and a.element == "H":
            continue
        out.append(a)
    return out


def min_distance(res_a, res_b):
    best = 1e9
    for a in atoms_of(res_a):
        for b in atoms_of(res_b):
            d = a - b
            if d < best:
                best = d
    return best


def ca_coord(res):
    if "CA" in res:
        return res["CA"].get_vector().get_array()
    # fallback centroid
    coords = [a.get_vector().get_array() for a in atoms_of(res)]
    return np.mean(coords, axis=0)


def load_struct(pdb_id):
    path = PDB_DIR / f"{pdb_id}.cif"
    return parser.get_structure(pdb_id, str(path))


def chain_by_id(model, cid):
    return model[cid]


def interface_for(pdb_id, spec, cutoff=4.5):
    struct = load_struct(pdb_id)
    model = struct[0]
    il4r = chain_by_id(model, spec["il4r"])
    il4r_res = [r for r in il4r.get_residues() if is_aa(r, standard=False) and r.id[0] == " "]
    partner_res = {}
    partner_atoms = []
    for cid, name in spec["partners"].items():
        ch = chain_by_id(model, cid)
        rr = [r for r in ch.get_residues() if is_aa(r, standard=False) and r.id[0] == " "]
        partner_res[name] = rr
        for r in rr:
            partner_atoms.extend(atoms_of(r))
    ns = NeighborSearch(partner_atoms)
    contacts = []  # per IL4R residue, partners within cutoff
    for r in il4r_res:
        hits = {}
        min_d = 1e9
        contacting_partners = set()
        for a in atoms_of(r):
            for pa in ns.search(a.get_coord(), cutoff):
                pr = pa.get_parent()
                if not is_aa(pr, standard=False):
                    continue
                pname = spec["partners"][pr.get_parent().id]
                d = a - pa
                if d < min_d:
                    min_d = d
                key = (pname, pr.id[1], pr.id[2].strip() or "", AA.get(pr.get_resname(), pr.get_resname()))
                prev = hits.get(key)
                if prev is None or d < prev:
                    hits[key] = d
                contacting_partners.add(pname)
        if hits:
            contacts.append({
                "pdb": pdb_id,
                "il4r_resseq": int(r.id[1]),
                "il4r_icode": r.id[2].strip() or "",
                "il4r_aa": AA.get(r.get_resname(), r.get_resname()),
                "min_dist": round(float(min_d), 3),
                "n_partner_residues": len(hits),
                "partners": sorted(contacting_partners),
                "partner_contacts": [
                    {"partner": k[0], "resseq": int(k[1]), "icode": k[2], "aa": k[3], "min_dist": round(float(v), 3)}
                    for k, v in sorted(hits.items(), key=lambda kv: kv[1])
                ],
            })
    return contacts


def buried_sasa_proxy(pdb_id, spec):
    """Simple residue burial: count IL4R heavy atoms within 4.5A of partner vs free.
    Not a full SASA; used only as a contact-density score (n atoms in contact)."""
    struct = load_struct(pdb_id)
    model = struct[0]
    il4r = chain_by_id(model, spec["il4r"])
    partner_atoms = []
    for cid in spec["partners"]:
        ch = chain_by_id(model, cid)
        for r in ch.get_residues():
            if is_aa(r, standard=False) and r.id[0] == " ":
                partner_atoms.extend(atoms_of(r))
    ns = NeighborSearch(partner_atoms)
    scores = {}
    for r in il4r.get_residues():
        if not (is_aa(r, standard=False) and r.id[0] == " "):
            continue
        n_contact_atoms = 0
        n_atoms = 0
        for a in atoms_of(r):
            n_atoms += 1
            if ns.search(a.get_coord(), 4.5):
                n_contact_atoms += 1
        if n_contact_atoms:
            scores[int(r.id[1])] = {
                "aa": AA.get(r.get_resname(), r.get_resname()),
                "n_contact_atoms": n_contact_atoms,
                "n_atoms": n_atoms,
                "frac": round(n_contact_atoms / n_atoms, 3),
            }
    return scores


def main():
    all_contacts = {}
    scores = {}
    for pdb_id, spec in STRUCTURES.items():
        print(f"analyzing {pdb_id}...", flush=True)
        c = interface_for(pdb_id, spec, cutoff=4.5)
        all_contacts[pdb_id] = c
        scores[pdb_id] = buried_sasa_proxy(pdb_id, spec)
        print(f"  {pdb_id}: {len(c)} IL4R residues within 4.5 A", flush=True)

    # Also a tighter 4.0 and looser 5.0 for sensitivity on key structures
    sensitivity = {}
    for pdb_id in ["3BPL", "3BPO", "6WGL", "1IAR"]:
        sensitivity[pdb_id] = {}
        for cut in (4.0, 4.5, 5.0):
            c = interface_for(pdb_id, STRUCTURES[pdb_id], cutoff=cut)
            sensitivity[pdb_id][str(cut)] = sorted(x["il4r_resseq"] for x in c)

    # Overlap of cytokine-facing residues vs dupilumab
    def resset(pdb, partner_filter=None):
        s = set()
        for row in all_contacts[pdb]:
            if partner_filter is None or any(p in partner_filter for p in row["partners"]):
                # if filter, require at least one matching partner
                if partner_filter is not None:
                    if not any(p in row["partners"] for p in partner_filter):
                        continue
                s.add(row["il4r_resseq"])
        return s

    il4_binary = resset("1IAR")
    il4_ternary = resset("3BPL", {"IL4"})
    il4_type2 = resset("3BPN", {"IL4"})
    il13_ternary = resset("3BPO", {"IL13"})
    il13_eng = resset("5E4E", {"IL13_engineered"})
    dup_all = resset("6WGL")
    dup_h = resset("6WGL", {"dupilumab_heavy"})
    dup_l = resset("6WGL", {"dupilumab_light"})
    gamma = resset("3BPL", {"IL2RG"})
    il13ra_from_il4 = resset("3BPN", {"IL13RA1"})
    il13ra_from_il13 = resset("3BPO", {"IL13RA1"})

    # consensus cytokine site: residues contacted by IL4 in >=2 structures OR by IL13
    il4_counts = defaultdict(int)
    for s in (il4_binary, il4_ternary, il4_type2):
        for r in s:
            il4_counts[r] += 1
    il4_consensus = {r for r, n in il4_counts.items() if n >= 2}
    il13_consensus = il13_ternary & il13_eng if il13_eng else il13_ternary
    # shared by both cytokines: in IL4 consensus AND IL13 (3BPO)
    shared_cytokine = il4_consensus & il13_ternary
    # any cytokine contact (union of consensus)
    cytokine_face = il4_consensus | il13_ternary

    summary = {
        "n_contacts_4.5A": {k: len(v) for k, v in all_contacts.items()},
        "sets": {
            "IL4_1IAR": sorted(il4_binary),
            "IL4_3BPL": sorted(il4_ternary),
            "IL4_3BPN": sorted(il4_type2),
            "IL13_3BPO": sorted(il13_ternary),
            "IL13eng_5E4E": sorted(il13_eng),
            "IL4_consensus_ge2": sorted(il4_consensus),
            "shared_IL4consensus_and_IL13_3BPO": sorted(shared_cytokine),
            "cytokine_face": sorted(cytokine_face),
            "dupilumab_all": sorted(dup_all),
            "dupilumab_heavy": sorted(dup_h),
            "dupilumab_light": sorted(dup_l),
            "IL2RG_on_IL4R_3BPL": sorted(gamma),
            "IL13RA1_on_IL4R_3BPN": sorted(il13ra_from_il4),
            "IL13RA1_on_IL4R_3BPO": sorted(il13ra_from_il13),
        },
        "overlap": {
            "dup_vs_IL4_consensus": sorted(dup_all & il4_consensus),
            "dup_vs_IL13": sorted(dup_all & il13_ternary),
            "dup_vs_shared_cytokine": sorted(dup_all & shared_cytokine),
            "dup_vs_cytokine_face": sorted(dup_all & cytokine_face),
            "dup_only": sorted(dup_all - cytokine_face),
            "cytokine_face_not_dup": sorted(cytokine_face - dup_all),
            "jaccard_dup_cytokine_face": (
                round(len(dup_all & cytokine_face) / len(dup_all | cytokine_face), 3)
                if (dup_all | cytokine_face) else None
            ),
            "fraction_shared_cytokine_covered_by_dup": (
                round(len(dup_all & shared_cytokine) / len(shared_cytokine), 3) if shared_cytokine else None
            ),
            "fraction_IL4_consensus_covered_by_dup": (
                round(len(dup_all & il4_consensus) / len(il4_consensus), 3) if il4_consensus else None
            ),
            "fraction_IL13_covered_by_dup": (
                round(len(dup_all & il13_ternary) / len(il13_ternary), 3) if il13_ternary else None
            ),
            "fraction_dup_residues_on_cytokine_face": (
                round(len(dup_all & cytokine_face) / len(dup_all), 3) if dup_all else None
            ),
        },
        "sensitivity_cutoffs": sensitivity,
    }

    # per-residue table
    all_res = sorted(set().union(*[set(summary["sets"][k]) for k in summary["sets"]]))
    # write TSV
    lines = ["il4r_resseq\taa\tIL4_1IAR\tIL4_3BPL\tIL4_3BPN\tIL13_3BPO\tIL13eng_5E4E\tdup_H\tdup_L\tdup_any\tIL2RG\ton_shared_cytokine\ton_cytokine_face\tmin_dist_IL4_3BPL\tmin_dist_IL13_3BPO\tmin_dist_dup"]
    def mind(pdb, resseq, partner=None):
        for row in all_contacts[pdb]:
            if row["il4r_resseq"] == resseq:
                if partner and partner not in row["partners"]:
                    # still may contact other; skip if filter
                    # compute min among filtered partner contacts
                    ds = [c["min_dist"] for c in row["partner_contacts"] if c["partner"] == partner]
                    return min(ds) if ds else ""
                return row["min_dist"]
        return ""

    aa_lookup = {}
    for pdb in all_contacts:
        for row in all_contacts[pdb]:
            aa_lookup[row["il4r_resseq"]] = row["il4r_aa"]

    for res in all_res:
        def flag(s):
            return "1" if res in s else "0"
        aa = aa_lookup.get(res, "")
        line = [
            str(res), aa,
            flag(il4_binary), flag(il4_ternary), flag(il4_type2), flag(il13_ternary), flag(il13_eng),
            flag(dup_h), flag(dup_l), flag(dup_all), flag(gamma),
            flag(shared_cytokine), flag(cytokine_face),
            str(mind("3BPL", res, "IL4")),
            str(mind("3BPO", res, "IL13")),
            str(mind("6WGL", res)),
        ]
        lines.append("\t".join(line))
    (OUT / "il4r_interface_residues.tsv").write_text("\n".join(lines) + "\n")
    (OUT / "interface_summary.json").write_text(json.dumps(summary, indent=2))

    # detailed contacts for dup and cytokines (only IL4R side + closest partner)
    detail_rows = ["pdb\til4r_resseq\til4r_aa\tmin_dist\tpartners\tclosest_partner\tclosest_partner_res\tclosest_partner_aa\tclosest_dist"]
    for pdb, rows in all_contacts.items():
        for row in rows:
            c0 = row["partner_contacts"][0]
            detail_rows.append("\t".join([
                pdb, str(row["il4r_resseq"]), row["il4r_aa"], str(row["min_dist"]),
                ",".join(row["partners"]), c0["partner"], f"{c0['aa']}{c0['resseq']}", c0["aa"], str(c0["min_dist"]),
            ]))
    (OUT / "il4r_contacts_detail.tsv").write_text("\n".join(detail_rows) + "\n")

    print(json.dumps(summary["overlap"], indent=2))
    print("shared cytokine residues", summary["sets"]["shared_IL4consensus_and_IL13_3BPO"])
    print("dup residues", summary["sets"]["dupilumab_all"])
    print("wrote", OUT)


if __name__ == "__main__":
    main()
