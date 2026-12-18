#!/usr/bin/env python3
"""Measure DX-2930 (lanadelumab) interface with human plasma kallikrein in PDB 4OGY/4OGX.

Uses deposited coordinates only. Maps protease residues to UniProt P03952 via
_struct_ref_seq (db_align_beg = 391 for entity 1).
"""
import json
import math
from collections import defaultdict
from pathlib import Path

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.MMCIFParser import MMCIFParser
import numpy as np

OUT = Path("/app/analysis/tables")
PDBDIR = Path("/app/analysis/structures/pdb")

# IMGT/Kabat-ish CDR ranges on the deposited antibody sequences (Chothia-like,
# confirmed against sequence motifs). Heavy chain entity starts at residue 1.
# Standard Chothia CDR definitions used as annotations, not as contact evidence.
HEAVY_CDR = {
    "H1": range(26, 33),   # 26-32 inclusive Chothia H1
    "H2": range(52, 57),   # 52-56
    "H3": range(95, 103),  # 95-102 Kabat/Chothia junction; we also report observed contacts
}
LIGHT_CDR = {
    "L1": range(24, 35),   # 24-34
    "L2": range(50, 57),   # 50-56
    "L3": range(89, 98),   # 89-97
}

# Catalytic triad of plasma kallikrein (chymotrypsin numbering His57/Asp102/Ser195
# corresponds to UniProt P03952 mature numbering). We will identify by sequence motif
# rather than assuming numbers: H-D-S of trypsin-like proteases.
# UniProt P03952 catalytic residues are annotated later from the record; hardcoded
# fallbacks are cross-checked against the sequence, not trusted alone.


def load_structure(pdb_id):
    parser = MMCIFParser(QUIET=True)
    return parser.get_structure(pdb_id, str(PDBDIR / f"{pdb_id}.cif"))


def residue_key(res):
    # (resname, auth? we use structure resseq which BioPython maps from label or auth)
    het, seq, icode = res.id
    return het, seq, icode, res.get_resname()


def atoms_of(res, heavy_only=True):
    for a in res.get_atoms():
        if heavy_only and a.element == "H":
            continue
        yield a


def min_distance(res_a, res_b):
    best = 1e9
    pair = None
    for a in atoms_of(res_a):
        va = a.coord
        for b in atoms_of(res_b):
            d = float(np.linalg.norm(va - b.coord))
            if d < best:
                best = d
                pair = (a.get_name(), b.get_name(), a.element, b.element)
    return best, pair


def ca_distance(res_a, res_b):
    if "CA" not in res_a or "CA" not in res_b:
        return None
    return float(np.linalg.norm(res_a["CA"].coord - res_b["CA"].coord))


def sasa_approx_not_used():
    pass


def chain_entity_map(cifdict):
    # asym id -> entity id
    asyms = cifdict.get("_struct_asym.id")
    ents = cifdict.get("_struct_asym.entity_id")
    return dict(zip(asyms, ents))


def uniprot_offset_for_entity(cifdict, entity_id="1"):
    """Return db_align_beg for the entity (UniProt residue of seq_id 1)."""
    eids = cifdict.get("_struct_ref.entity_id")
    # struct_ref_seq
    ref_ids = cifdict.get("_struct_ref_seq.ref_id")
    db_beg = cifdict.get("_struct_ref_seq.db_align_beg")
    seq_beg = cifdict.get("_struct_ref_seq.seq_align_beg")
    # map ref_id -> entity via struct_ref
    ref_to_ent = dict(zip(cifdict.get("_struct_ref.id"), cifdict.get("_struct_ref.entity_id")))
    for r, b, sb in zip(ref_ids, db_beg, seq_beg):
        if ref_to_ent.get(r) == entity_id:
            return int(b) - int(sb) + 1  # uniprot = seq_id + offset, offset = db_beg - seq_beg
    return None


def auth_to_label_seq(cifdict, auth_chain):
    """Map (auth_seq_num) -> label seq_id for a pdb strand."""
    strands = cifdict["_pdbx_poly_seq_scheme.pdb_strand_id"]
    auth = cifdict["_pdbx_poly_seq_scheme.auth_seq_num"]
    seq = cifdict["_pdbx_poly_seq_scheme.seq_id"]
    mons = cifdict["_pdbx_poly_seq_scheme.mon_id"]
    mapping = {}
    for s, a, q, m in zip(strands, auth, seq, mons):
        if s == auth_chain and a not in (".", "?"):
            mapping[int(a)] = (int(q), m)
    return mapping


# BioPython MMCIFParser uses auth_seq_id as residue id by default? We'll check empirically.

AA3 = {
    "ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
    "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
    "THR":"T","TRP":"W","TYR":"Y","VAL":"V","MSE":"M",
}


def analyze_complex(pdb_id, pairs):
    """pairs: list of (antigen_chain, heavy_chain, light_chain) using BioPython chain ids.
    BioPython chain ids for mmCIF are often auth chain ids (pdb_strand_id).
    """
    structure = load_structure(pdb_id)
    cif = MMCIF2Dict(str(PDBDIR / f"{pdb_id}.cif"))
    model = structure[0]
    print("CHAINS", pdb_id, list(model.child_dict))
    # print a few residue ids from chain A
    results = []
    for ag, hc, lc in pairs:
        Ag = model[ag]
        H = model[hc]
        L = model[lc]
        # label mapping
        ag_map = auth_to_label_seq(cif, ag)
        offset = uniprot_offset_for_entity(cif, "1")
        contacts = []
        # precompute antigen residues with CA
        ag_res = [r for r in Ag.get_residues() if r.id[0] == " "]
        h_res = [r for r in H.get_residues() if r.id[0] == " "]
        l_res = [r for r in L.get_residues() if r.id[0] == " "]
        for ar in ag_res:
            best_h = (1e9, None)
            best_l = (1e9, None)
            h_hits = []
            l_hits = []
            for hr in h_res:
                d, pair = min_distance(ar, hr)
                if d < best_h[0]:
                    best_h = (d, (hr, pair))
                if d <= 4.5:
                    h_hits.append((hr.id[1], hr.get_resname(), d, pair))
            for lr in l_res:
                d, pair = min_distance(ar, lr)
                if d < best_l[0]:
                    best_l = (d, (lr, pair))
                if d <= 4.5:
                    l_hits.append((lr.id[1], lr.get_resname(), d, pair))
            if best_h[0] <= 4.5 or best_l[0] <= 4.5:
                seq_id, mon = ag_map.get(ar.id[1], (None, None))
                uniprot = (seq_id + offset - 1) if (seq_id and offset) else None
                # actually offset = db_beg - seq_beg + ? Let's define uniprot = db residue
                # offset returned as db_beg - seq_beg + 1, and uniprot = seq_id + offset - 1
                # = seq_id + db_beg - seq_beg. If seq_beg=1, uniprot = seq_id + db_beg - 1. Correct.
                contacts.append({
                    "pdb": pdb_id,
                    "ag_chain": ag,
                    "auth_resseq": ar.id[1],
                    "resname": ar.get_resname(),
                    "aa": AA3.get(ar.get_resname(), "X"),
                    "label_seq_id": seq_id,
                    "uniprot_pos": uniprot,
                    "min_heavy": round(best_h[0], 3) if best_h[0] < 1e8 else None,
                    "min_light": round(best_l[0], 3) if best_l[0] < 1e8 else None,
                    "n_heavy_atoms_le_4_5": len(h_hits),
                    "n_light_atoms_le_4_5": len(l_hits),
                    "heavy_contacts": [
                        {"resseq": a, "resname": b, "aa": AA3.get(b,"X"), "dist": round(c,3), "atoms": d}
                        for a,b,c,d in sorted(h_hits, key=lambda x: x[2])[:8]
                    ],
                    "light_contacts": [
                        {"resseq": a, "resname": b, "aa": AA3.get(b,"X"), "dist": round(c,3), "atoms": d}
                        for a,b,c,d in sorted(l_hits, key=lambda x: x[2])[:8]
                    ],
                })
        # antibody paratope residues
        para = []
        for chain_name, residues, kind in ((hc, h_res, "H"), (lc, l_res, "L")):
            for br in residues:
                mind = 1e9
                n = 0
                for ar in ag_res:
                    d, pair = min_distance(br, ar)
                    if d < mind:
                        mind = d
                    if d <= 4.5:
                        n += 1
                if mind <= 4.5:
                    para.append({
                        "pdb": pdb_id,
                        "chain": chain_name,
                        "kind": kind,
                        "resseq": br.id[1],
                        "resname": br.get_resname(),
                        "aa": AA3.get(br.get_resname(),"X"),
                        "min_dist": round(mind,3),
                        "n_ag_residues_le_4_5": n,
                    })
        results.append({"contacts": contacts, "paratope": para, "offset": offset, "pair": (ag,hc,lc)})
        print(pdb_id, "pair", ag,hc,lc, "antigen contact residues <=4.5A", len(contacts), "paratope", len(para), "offset", offset)
    return results


def catalytic_geometry(pdb_id, chain, his_auth, asp_auth, ser_auth, ligand_resnames=None):
    structure = load_structure(pdb_id)
    model = structure[0]
    ch = model[chain]
    def get(num):
        # residue id
        for r in ch.get_residues():
            if r.id[0] == " " and r.id[1] == num:
                return r
        return None
    H, D, S = get(his_auth), get(asp_auth), get(ser_auth)
    out = {"pdb": pdb_id, "chain": chain, "his": his_auth, "asp": asp_auth, "ser": ser_auth}
    if not (H and D and S):
        out["missing"] = True
        print("missing catalytic", pdb_id, his_auth, asp_auth, ser_auth, "found", bool(H), bool(D), bool(S))
        return out
    # His NE2 / ND1 to Ser OG, Asp OD to His ND1
    def atom(res, names):
        for n in names:
            if n in res:
                return res[n]
        return None
    his_nd = atom(H, ["ND1"])
    his_ne = atom(H, ["NE2"])
    ser_og = atom(S, ["OG"])
    asp_od1 = atom(D, ["OD1"])
    asp_od2 = atom(D, ["OD2"])
    def dist(a,b):
        if a is None or b is None:
            return None
        return round(float(np.linalg.norm(a.coord - b.coord)), 3)
    out.update({
        "his_nd1_asp_od1": dist(his_nd, asp_od1),
        "his_nd1_asp_od2": dist(his_nd, asp_od2),
        "his_ne2_ser_og": dist(his_ne, ser_og),
        "his_nd1_ser_og": dist(his_nd, ser_og),
        "ser_og_to_his_ne2": dist(ser_og, his_ne),
    })
    # nearest hetero atom to SER OG and HIS NE2
    if ser_og is not None:
        best = 1e9
        bestinfo = None
        for res in ch.get_residues():
            if res.id[0] == " ":
                continue
            if res.get_resname() in ("HOH","WAT","DOD"):
                continue
            for a in res.get_atoms():
                if a.element == "H":
                    continue
                d = float(np.linalg.norm(a.coord - ser_og.coord))
                if d < best:
                    best = d
                    bestinfo = (res.get_resname(), res.id[1], a.get_name(), round(d,3))
        # also other chains? benzamidine may be separate chain
        model = ch.get_parent()
        for och in model:
            if och.id == ch.id:
                continue
            for res in och.get_residues():
                if res.id[0] == " ":
                    # skip protein
                    if res.get_resname() in AA3:
                        continue
                if res.get_resname() in ("HOH","WAT"):
                    continue
                for a in res.get_atoms():
                    if a.element == "H":
                        continue
                    d = float(np.linalg.norm(a.coord - ser_og.coord))
                    if d < best:
                        best = d
                        bestinfo = (och.id, res.get_resname(), res.id, a.get_name(), round(d,3))
        out["nearest_hetero_to_ser_og"] = bestinfo
    print(pdb_id, json.dumps(out))
    return out


if __name__ == "__main__":
    # Determine BioPython chain ids. For 4OGY entity map said asym A,B are kallikrein,
    # C,E heavy? Wait struct_ref_seq strands were A,B kallikrein; H,M heavy; L,N light.
    # BioPython often uses auth ids. We'll detect by sequence length.
    r_ogy = analyze_complex("4OGY", [("A","H","L"), ("B","M","N")])
    r_ogx = analyze_complex("4OGX", [("A","H","L")])
    allr = {"4OGY": r_ogy, "4OGX": r_ogx}
    # catalytic: need auth residue numbers. UniProt 434 His? We'll locate by scanning sequence.
    # Print residue sequence with auth numbers for chain A of 2ANY and 4OGY.
    def dump_seq(pdb, chain):
        st = load_structure(pdb)
        rows=[]
        for r in st[0][chain].get_residues():
            if r.id[0] != " ":
                continue
            rows.append((r.id[1], AA3.get(r.get_resname(), "X")))
        seq="".join(a for _,a in rows)
        print(pdb, chain, "n", len(rows), "first auth", rows[0], "last", rows[-1])
        print(seq)
        return rows, seq
    rows, seq = dump_seq("4OGY","A")
    # Find catalytic motifs: GDSGG around ser, and TAAHC for his
    for motif, name in [("TAAHC","his_region"), ("GDSGG","ser_region"), ("DITA","asp_region")]:
        i = seq.find(motif)
        print("motif", motif, "at seq index", i, "auth", rows[i][0] if i>=0 else None)
    Path("/app/analysis/tables/interface_raw.json").write_text(json.dumps(allr, indent=2))
    print("wrote interface_raw.json")
