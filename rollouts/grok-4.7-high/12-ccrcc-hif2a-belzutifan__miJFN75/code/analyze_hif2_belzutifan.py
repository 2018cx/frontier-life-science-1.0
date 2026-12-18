#!/usr/bin/env python3
"""Recompute HIF-2A workbook statistics and 7W80 ligand contacts."""
from __future__ import annotations

import csv
import json
import math
import statistics
from collections import Counter
from pathlib import Path

import openpyxl
from scipy import stats as sst

ROOT = Path("/app/analysis")
WB_A = ROOT / "JCI201639.sdval.xlsx"
CIF = ROOT / "structures" / "7w80.cif"
TABLES = ROOT / "tables"
TABLES.mkdir(parents=True, exist_ok=True)

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}


def clean(v):
    if isinstance(v, str):
        return v.replace("\xa0", " ").strip()
    return v


def nums(values):
    return [float(v) for v in values if isinstance(v, (int, float)) and not isinstance(v, bool)]


def welch(a, b):
    a, b = nums(a), nums(b)
    na, nb = len(a), len(b)
    ma, mb = statistics.fmean(a), statistics.fmean(b)
    sa, sb = statistics.stdev(a), statistics.stdev(b)
    va, vb = sa ** 2, sb ** 2
    se = math.sqrt(va / na + vb / nb)
    t = (ma - mb) / se
    df = (va / na + vb / nb) ** 2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1))
    p = float(sst.t.sf(abs(t), df) * 2)
    sp = math.sqrt(((na - 1) * va + (nb - 1) * vb) / (na + nb - 2))
    g = ((ma - mb) / sp) * (1 - 3 / (4 * (na + nb) - 9))
    return {
        "n_a": na, "n_b": nb, "mean_a": ma, "sd_a": sa, "mean_b": mb, "sd_b": sb,
        "ratio_a_over_b": ma / mb, "mean_diff": ma - mb, "t": t, "df": df,
        "p_two_sided": p, "hedges_g": g,
    }


def row_nums(ws, r, c0, c1):
    return [ws.cell(r, c).value for c in range(c0, c1 + 1)]


def groups_of(values, n=3):
    vals = nums(values)
    return [vals[i:i + n] for i in range(0, len(vals) - len(vals) % n, n)]


def add(rows, panel, contrast, result):
    row = {"panel": panel, "contrast": contrast}
    row.update(result)
    rows.append(row)


def write_rows(path, rows):
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def analyze_workbook():
    wb = openpyxl.load_workbook(WB_A, data_only=True)
    rows = []
    ws = wb["Figure 1"]
    conditions = ["THOC2_sg1", "THOC2_sg2", "ALYREF_sg1", "ALYREF_sg2"]
    for r, line in [(3, "786-O"), (4, "A498"), (5, "HKC8")]:
        chunks = groups_of(row_nums(ws, r, 2, 16), 3)
        for cond, chunk in zip(conditions, chunks[1:]):
            add(rows, f"Figure 1J {line}", f"{cond} vs sgCtrl", welch(chunk, chunks[0]))

    guides = ["sgCtrl", "THOC2_sg1", "THOC2_sg2", "ALYREF_sg1", "ALYREF_sg2"]
    parsed = {}
    for r, guide in zip(range(8, 13), guides):
        parsed[guide] = {"EV": nums(row_nums(ws, r, 2, 4)), "HIF2_WT": nums(row_nums(ws, r, 5, 7))}
    for guide in guides[1:]:
        add(rows, "Figure 1L 786-O EV", f"{guide} vs sgCtrl", welch(parsed[guide]["EV"], parsed["sgCtrl"]["EV"]))
        add(rows, "Figure 1L 786-O", f"HIF2_WT {guide} vs EV {guide}", welch(parsed[guide]["HIF2_WT"], parsed[guide]["EV"]))
    add(rows, "Figure 1L 786-O", "HIF2_WT sgCtrl vs EV sgCtrl", welch(parsed["sgCtrl"]["HIF2_WT"], parsed["sgCtrl"]["EV"]))

    ws = wb["Figure 2"]
    for r, name in [
        (3, "Figure 2L Epas1"), (7, "Figure 2M HIF2a"), (11, "Figure 2N HIF2a"),
        (15, "Figure 2O HIF2a"), (19, "Figure 2P HIF2a"), (23, "Figure 2Q HIF2a"),
        (27, "Figure 2R HIF2a"), (31, "Figure 2S unlabeled"),
    ]:
        ctrl, sg1, sg2 = groups_of(row_nums(ws, r, 2, 10), 3)
        add(rows, name, "SOCS3_sg1 vs sgCtrl", welch(sg1, ctrl))
        add(rows, name, "SOCS3_sg2 vs sgCtrl", welch(sg2, ctrl))

    ws = wb["Supplement Figure 2"]
    ctrl, sg1, sg2 = groups_of(row_nums(ws, 86, 2, 10), 3)
    add(rows, "Supplement Figure 2N HIF2a", "SOCS3_sg1 vs sgCtrl", welch(sg1, ctrl))
    add(rows, "Supplement Figure 2N HIF2a", "SOCS3_sg2 vs sgCtrl", welch(sg2, ctrl))
    current = None
    for r in range(45, 83):
        line = clean(ws.cell(r, 1).value)
        gene = clean(ws.cell(r, 2).value)
        if line:
            current = line
        if not gene:
            continue
        ctrl, sg1, sg2 = groups_of(row_nums(ws, r, 3, 11), 3)
        if min(len(ctrl), len(sg1), len(sg2)) != 3:
            continue
        add(rows, f"Supplement Figure 2L {current} {gene}", "SOCS3_sg1 vs sgctrl", welch(sg1, ctrl))
        add(rows, f"Supplement Figure 2L {current} {gene}", "SOCS3_sg2 vs sgctrl", welch(sg2, ctrl))

    ws = wb["Figure 3"]
    for r, name in [(3, "Figure 3C HIF2a"), (7, "Figure 3D HIF2a")]:
        add(rows, name, "SOCS3_OE vs EV", welch(nums(row_nums(ws, r, 8, 13)), nums(row_nums(ws, r, 2, 7))))
    for r, name in [(11, "Figure 3H"), (15, "Figure 3I"), (19, "Figure 3J")]:
        ev, socs, gfp, hif = groups_of(row_nums(ws, r, 2, 13), 3)
        add(rows, name, "SOCS3 vs EV", welch(socs, ev))
        add(rows, name, "SOCS3+GFP vs SOCS3", welch(gfp, socs))
        add(rows, name, "SOCS3+HIF2a vs SOCS3+GFP", welch(hif, gfp))
    add(rows, "Figure 3N week 10", "SOCS3_OE vs EV", welch(nums(row_nums(ws, 33, 10, 17)), nums(row_nums(ws, 33, 2, 9))))
    add(rows, "Figure 3Q week 10", "SOCS3 vs EV", welch(nums(row_nums(ws, 46, 2, 11)), nums(row_nums(ws, 46, 12, 21))))
    add(rows, "Figure 3S", "SOCS3 vs EV", welch(nums(row_nums(ws, 50, 2, 11)), nums(row_nums(ws, 50, 12, 21))))
    add(rows, "Figure 3V", "SOCS3 vs EV", welch(nums(row_nums(ws, 54, 2, 11)), nums(row_nums(ws, 54, 12, 21))))

    ws = wb["Supplement Figure 4"]
    for r, line in [(9, "786-O"), (10, "A498"), (11, "UMRC2")]:
        z, d2, d5 = groups_of(row_nums(ws, r, 2, 10), 3)
        add(rows, f"Supplement Figure 4J {line}", "2uM vs 0uM", welch(d2, z))
        add(rows, f"Supplement Figure 4J {line}", "5uM vs 0uM", welch(d5, z))
    ctrl, r2, r5, pt = groups_of(row_nums(ws, 20, 2, 13), 3)
    add(rows, "Supplement Figure 4N", "Ruxo_2uM vs Ctrl", welch(r2, ctrl))
    add(rows, "Supplement Figure 4N", "Ruxo_5uM vs Ctrl", welch(r5, ctrl))
    add(rows, "Supplement Figure 4N", "PT2977_2uM vs Ctrl", welch(pt, ctrl))
    top_ev, top_oe = groups_of(row_nums(ws, 15, 2, 7), 3)
    bot_ev, bot_oe = groups_of(row_nums(ws, 16, 2, 7), 3)
    add(rows, "Supplement Figure 4L row2 vs row1", "EV", welch(bot_ev, top_ev))
    add(rows, "Supplement Figure 4L row2", "HIF2a_OE vs EV", welch(bot_oe, bot_ev))
    add(rows, "Supplement Figure 4L row1", "HIF2a_OE vs EV", welch(top_oe, top_ev))

    ws = wb["Figure 4"]
    add(rows, "Figure 4W", "RUXO vs PBS", welch(nums(row_nums(ws, 37, 9, 15)), nums(row_nums(ws, 37, 2, 8))))
    add(rows, "Figure 4X week 10", "RUXO vs PBS", welch(nums(row_nums(ws, 47, 9, 15)), nums(row_nums(ws, 47, 2, 8))))

    ws = wb["FIgure 6"]
    d_groups = groups_of(row_nums(ws, 3, 2, 34), 3)
    f_groups = groups_of(row_nums(ws, 7, 2, 31), 3)
    d_labels = ["sgctrl", "sg1", "sg2", "sg3", "sg4", "sg5", "sg6", "sg7", "sg8", "sg9", "sgmix"]
    f_labels = ["sgctrl", "sg1", "sg2", "sg3", "sg4", "sg5", "sg6", "sg7", "sg8", "sg9"]
    for lab, grp in zip(d_labels[1:], d_groups[1:]):
        add(rows, "Figure 6D", f"{lab} vs sgctrl", welch(grp, d_groups[0]))
    for lab, grp in zip(f_labels[1:], f_groups[1:]):
        add(rows, "Figure 6F", f"{lab} vs sgctrl", welch(grp, f_groups[0]))
    guides_i = ["sgCtrl", "sg3", "sg5", "sg8", "sg9"]
    gfp = dict(zip(guides_i, groups_of(row_nums(ws, 11, 2, 16), 3)))
    hif = dict(zip(guides_i, groups_of(row_nums(ws, 12, 2, 16), 3)))
    for guide in guides_i[1:]:
        add(rows, "Figure 6I SOCS3+GFP", f"{guide} vs sgCtrl", welch(gfp[guide], gfp["sgCtrl"]))
        add(rows, "Figure 6I", f"HIF2a {guide} vs GFP {guide}", welch(hif[guide], gfp[guide]))
    add(rows, "Figure 6I", "HIF2a sgCtrl vs GFP sgCtrl", welch(hif["sgCtrl"], gfp["sgCtrl"]))
    write_rows(TABLES / "workbook_a_welch.csv", rows)
    return rows


def analyze_structure():
    lines = CIF.read_text().splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith("_atom_site.group_PDB"))
    headers, i = [], start
    while lines[i].startswith("_atom_site."):
        headers.append(lines[i][len("_atom_site."):].strip())
        i += 1
    atoms = []
    while i < len(lines) and not lines[i].startswith("#"):
        tok = lines[i].split()
        if len(tok) == len(headers):
            atoms.append(dict(zip(headers, tok)))
        i += 1
    lig = [a for a in atoms if a["label_comp_id"] == "72Q"]
    prot = [a for a in atoms if a["group_PDB"] == "ATOM"]

    def xyz(atom):
        return tuple(float(atom[k]) for k in ("Cartn_x", "Cartn_y", "Cartn_z"))

    lig_xyz = [(a, xyz(a)) for a in lig]
    seen = {}
    for atom in prot:
        x = xyz(atom)
        md = min(math.dist(x, y) for _, y in lig_xyz)
        key = (atom["auth_asym_id"], int(float(atom["auth_seq_id"])), atom["auth_comp_id"], atom["label_seq_id"])
        rec = seen.setdefault(key, {"min": 99.0, "n4": 0, "n35": 0})
        rec["min"] = min(rec["min"], md)
        if md <= 4.0:
            rec["n4"] += 1
        if md <= 3.5:
            rec["n35"] += 1
    contacts = []
    for (chain, seq, comp, label), rec in seen.items():
        if rec["min"] <= 4.0:
            contacts.append({
                "chain": chain, "auth_seq": seq, "resname": comp, "aa": AA3.get(comp, "?"),
                "label_seq_id": label, "min_distance_A": round(rec["min"], 3),
                "n_heavy_within_4A": rec["n4"], "n_heavy_within_3_5A": rec["n35"],
            })
    contacts.sort(key=lambda r: (r["chain"], r["auth_seq"]))
    write_rows(TABLES / "7w80_contacts_4A.csv", contacts)
    polar = []
    for atom in prot:
        if atom["type_symbol"] not in "NOS":
            continue
        x = xyz(atom)
        for lig_atom, y in lig_xyz:
            if lig_atom["type_symbol"] not in "NOSF":
                continue
            dist = math.dist(x, y)
            if dist <= 3.5:
                polar.append({
                    "chain": atom["auth_asym_id"],
                    "residue": f"{atom['auth_comp_id']}{atom['auth_seq_id']}",
                    "protein_atom": atom["auth_atom_id"],
                    "ligand_atom": lig_atom["auth_atom_id"],
                    "ligand_element": lig_atom["type_symbol"],
                    "distance_A": round(dist, 3),
                })
    write_rows(TABLES / "7w80_polar_contacts_3_5A.csv", polar)
    summary = {
        "n_atoms": len(atoms),
        "n_ligand_atoms": len(lig),
        "ligand_elements": dict(Counter(a["type_symbol"] for a in lig)),
        "ligand_B_mean": statistics.fmean(float(a["B_iso_or_equiv"]) for a in lig),
        "ligand_auth_chains": sorted({a["auth_asym_id"] for a in lig}),
        "n_contacts_4A": len(contacts),
        "min_distance_to_chain_A": min(
            math.dist(xyz(a), y) for a in prot if a["auth_asym_id"] == "A" for _, y in lig_xyz
        ),
    }
    (TABLES / "7w80_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


if __name__ == "__main__":
    rows = analyze_workbook()
    summary = analyze_structure()
    print(f"comparisons {len(rows)}")
    print(json.dumps(summary))
