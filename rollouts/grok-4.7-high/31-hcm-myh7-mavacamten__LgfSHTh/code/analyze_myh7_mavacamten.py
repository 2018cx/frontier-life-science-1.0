#!/usr/bin/env python3
"""Rebuild disease-target and target-drug evidence for MYH7 and mavacamten.

Inputs (downloaded raw records under /app/data/raw):
  P12883.fasta, P12883.txt                         UniProt myosin-7
  gtex_myh.tsv                                     GTEx v8 median TPM, MYH* rows
  sarcomere_constraint.tsv                         gnomAD v4.1 constraint, sarcomere genes
  clinvar_myh7_hcm_esummary.xml                    ClinVar esummary, MYH7 AND hypertrophic[dis]
  clinvar_myh7_benign_esummary.xml                 ClinVar esummary, MYH7 benign/likely benign query
  mavacamten.sdf, pdb/XB2.sdf                      PubChem CID 117761397 and RCSB ligand XB2
  pdb/{8QYP,8QYR,8QYQ,9GZ1,9GZ2,9YP9,9YR7}.cif     myosin structures

Outputs tables under /app/analysis/tables and figures under /app/analysis/figures.
"""
from __future__ import annotations

import csv
import math
import re
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from Bio.Align import PairwiseAligner
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
from scipy.stats import binomtest, fisher_exact

RAW = Path("/app/data/raw")
TAB = Path("/app/analysis/tables")
FIG = Path("/app/analysis/figures")
TAB.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

MOTOR = (85, 778)  # UniProt myosin motor domain
POCKET = {120, 163, 164, 167, 168, 170, 666, 710, 711, 712, 713, 721, 722, 770, 774}
NEAR = set()
for p in POCKET:
    NEAR |= set(range(p - 2, p + 3))
PROTEIN_LEN = 1935


def tokenize(line: str) -> list[str]:
    out, cur, q = [], "", None
    for ch in line:
        if q:
            if ch == q:
                q = None
            else:
                cur += ch
        elif ch in "'\"":
            q = ch
        elif ch.isspace():
            if cur:
                out.append(cur)
                cur = ""
        else:
            cur += ch
    if cur:
        out.append(cur)
    return out


def load_esummary(path: Path) -> list[dict]:
    text = path.read_text(errors="replace")
    rows = []
    for part in text.split("<?xml")[1:]:
        root = ET.fromstring("<?xml" + part)
        for ds in root.findall(".//DocumentSummary"):
            germ = ds.find("germline_classification")
            traits = [t.text for t in ds.findall(".//trait_set/trait/trait_name") if t.text]
            genes = [g.text for g in ds.findall("./genes/gene/symbol") if g.text]
            rows.append(
                {
                    "uid": ds.get("uid"),
                    "title": ds.findtext("title") or "",
                    "sig": (germ.findtext("description") if germ is not None else "") or "",
                    "rev": (germ.findtext("review_status") if germ is not None else "") or "",
                    "prot": (ds.findtext("protein_change") or "").strip(),
                    "traits": "|".join(traits),
                    "genes": genes,
                }
            )
    return rows


def parse_changes(prot: str) -> list[tuple[str, int, str]]:
    out = []
    for m in re.finditer(r"([A-Z])(\d+)([A-Z\*])", prot or ""):
        c = (m.group(1), int(m.group(2)), m.group(3))
        if c not in out:
            out.append(c)
    return out


def bucket(sig: str) -> str:
    s = (sig or "").lower()
    if "conflict" in s:
        return "conflicting"
    has_p, has_b = "pathogenic" in s, "benign" in s
    if has_p and not has_b:
        return "P/LP"
    if has_b and not has_p:
        return "B/LB"
    if "uncertain" in s:
        return "VUS"
    return "other"


def missense_records(rows, require_hcm: bool) -> list[dict]:
    out = {}
    for r in rows:
        if "MYH7" not in r["genes"]:
            continue
        if require_hcm and "hypertrophic cardiomyopathy" not in r["traits"].lower():
            continue
        ch = parse_changes(r["prot"])
        if len(ch) != 1:
            continue
        aa_from, pos, aa_to = ch[0]
        if aa_to in {"*", "X"} or not (1 <= pos <= PROTEIN_LEN):
            continue
        out[r["uid"]] = {
            "uid": r["uid"],
            "prot": f"{aa_from}{pos}{aa_to}",
            "pos": pos,
            "aa_from": aa_from,
            "aa_to": aa_to,
            "sig": r["sig"],
            "bucket": bucket(r["sig"]),
            "rev": r["rev"],
            "traits": r["traits"],
            "in_motor": MOTOR[0] <= pos <= MOTOR[1],
            "in_pocket": pos in POCKET,
            "near": pos in NEAR,
            "in_rod": pos > 810,
            "criteria": "criteria provided" in r["rev"],
            "multi": any(x in r["rev"] for x in ("multiple submitters", "expert panel", "practice guideline")),
            "expert": any(x in r["rev"] for x in ("expert panel", "practice guideline")),
        }
    return list(out.values())


def write_variant_table(hcm_rows, all_rows) -> None:
    hcm_m = missense_records(hcm_rows, require_hcm=True)
    all_m = missense_records(all_rows, require_hcm=False)
    hcm_uids = {r["uid"] for r in hcm_rows}
    path = TAB / "myh7_missense_classified.tsv"
    fields = [
        "uid", "prot", "pos", "aa_from", "aa_to", "bucket", "sig", "rev",
        "in_motor", "in_pocket", "near", "in_rod", "criteria", "multi", "expert",
        "hcm_trait", "traits",
    ]
    with path.open("w") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in all_m:
            rec = dict(r)
            rec["hcm_trait"] = r["uid"] in hcm_uids and "hypertrophic cardiomyopathy" in r["traits"].lower()
            w.writerow(rec)
    return hcm_m, all_m


def contingency(a_rows, b_rows, pred):
    a = sum(1 for r in a_rows if pred(r))
    b = len(a_rows) - a
    c = sum(1 for r in b_rows if pred(r))
    d = len(b_rows) - c
    odd, p = fisher_exact([[a, b], [c, d]])
    return a, b, c, d, odd, p


def disease_stats(hcm_m, all_m) -> None:
    plp = [r for r in hcm_m if r["bucket"] == "P/LP"]
    blb = [r for r in all_m if r["bucket"] == "B/LB"]
    vus = [r for r in all_m if r["bucket"] == "VUS"]
    plp_c = [r for r in plp if r["criteria"]]
    blb_c = [r for r in blb if r["criteria"]]
    plp_m = [r for r in plp if r["multi"]]
    blb_m = [r for r in blb if r["multi"]]
    rows_out = []
    comparisons = [
        ("HCM_PLP_vs_BLB", plp, blb),
        ("HCM_PLP_criteria_vs_BLB_criteria", plp_c, blb_c),
        ("HCM_PLP_multi_vs_BLB_multi", plp_m, blb_m),
    ]
    preds = {
        "motor_85_778": lambda r: r["in_motor"],
        "rod_gt_810": lambda r: r["in_rod"],
        "pocket_exact": lambda r: r["in_pocket"],
        "pocket_pm2": lambda r: r["near"],
    }
    lines = ["comparison\tfeature\tn_pos_A\tn_neg_A\tn_pos_B\tn_neg_B\tOR\tp_fisher"]
    for name, A, B in comparisons:
        for feat, pred in preds.items():
            a, b, c, d, odd, p = contingency(A, B, pred)
            lines.append(f"{name}\t{feat}\t{a}\t{b}\t{c}\t{d}\t{odd}\t{p}")
            rows_out.append((name, feat, a, len(A), c, len(B), odd, p))
    # binomial vs length
    motor_len = MOTOR[1] - MOTOR[0] + 1
    p_motor = motor_len / PROTEIN_LEN
    p_near = len(NEAR) / PROTEIN_LEN
    near_in_motor = [p for p in NEAR if MOTOR[0] <= p <= MOTOR[1]]
    p_near_motor = len(near_in_motor) / motor_len
    bin_lines = ["set\tn\tfeature\tk\texpected_fraction\tp_binom_greater"]
    for label, rows in [("HCM_PLP", plp), ("HCM_PLP_criteria", plp_c), ("BLB", blb), ("VUS", vus)]:
        n = len(rows)
        for feat, k, p0 in [
            ("motor", sum(r["in_motor"] for r in rows), p_motor),
            ("pocket_pm2", sum(r["near"] for r in rows), p_near),
        ]:
            if n:
                pv = binomtest(k, n, p0, alternative="greater").pvalue
            else:
                pv = float("nan")
            bin_lines.append(f"{label}\t{n}\t{feat}\t{k}\t{p0}\t{pv}")
        n_m = sum(r["in_motor"] for r in rows)
        k_m = sum(r["near"] and r["in_motor"] for r in rows)
        if n_m:
            pv = binomtest(k_m, n_m, p_near_motor, alternative="greater").pvalue
        else:
            pv = float("nan")
        bin_lines.append(f"{label}\t{n_m}\tnear_within_motor\t{k_m}\t{p_near_motor}\t{pv}")
    (TAB / "disease_fisher.tsv").write_text("\n".join(lines) + "\n")
    (TAB / "disease_binomial.tsv").write_text("\n".join(bin_lines) + "\n")
    # histogram
    bins = list(range(1, PROTEIN_LEN + 100, 100))
    hist_lines = ["bin_start\tbin_end\tPLP\tBLB\tVUS"]
    for start in bins:
        end = min(start + 99, PROTEIN_LEN)
        hist_lines.append(
            "\t".join(
                map(
                    str,
                    [
                        start,
                        end,
                        sum(start <= r["pos"] <= end for r in plp),
                        sum(start <= r["pos"] <= end for r in blb),
                        sum(start <= r["pos"] <= end for r in vus),
                    ],
                )
            )
        )
    (TAB / "missense_position_bins.tsv").write_text("\n".join(hist_lines) + "\n")
    return plp, blb, vus


def gtex_and_constraint() -> None:
    lines = (RAW / "gtex_myh.tsv").read_text().splitlines()
    header = None
    data = {}
    for line in lines:
        if line.startswith("#") or (line and line[0].isdigit()):
            continue
        parts = line.split("\t")
        if header is None:
            header = parts
            continue
        data[parts[1]] = {h: float(v) for h, v in zip(header[2:], parts[2:])}
    tissues = header[2:]
    my = data["MYH7"]
    ranked = sorted(((my[t], t) for t in tissues), reverse=True)
    with (TAB / "gtex_myh7_tissues.tsv").open("w") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["rank", "tissue", "MYH7_median_tpm", "MYH6_median_tpm"])
        for i, (v, t) in enumerate(ranked, 1):
            w.writerow([i, t, v, data["MYH6"][t]])
    vals = [my[t] for t in tissues]
    mx = max(vals)
    tau = sum(1 - v / mx for v in vals) / (len(vals) - 1)
    total = sum(vals)
    (TAB / "gtex_myh7_summary.tsv").write_text(
        "metric\tvalue\n"
        f"n_tissues\t{len(vals)}\n"
        f"left_ventricle_tpm\t{my['Heart - Left Ventricle']}\n"
        f"atrial_appendage_tpm\t{my['Heart - Atrial Appendage']}\n"
        f"skeletal_muscle_tpm\t{my['Muscle - Skeletal']}\n"
        f"lv_fraction_of_sum\t{my['Heart - Left Ventricle'] / total}\n"
        f"heart_plus_skeletal_fraction\t{(my['Heart - Left Ventricle'] + my['Heart - Atrial Appendage'] + my['Muscle - Skeletal']) / total}\n"
        f"tau\t{tau}\n"
        f"max_tissue\tHeart - Left Ventricle\n"
    )
    # constraint mane+ensembl rows
    with (RAW / "sarcomere_constraint.tsv").open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    seen = set()
    with (TAB / "gnomad_constraint_sarcomere.tsv").open("w") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gene", "transcript", "lof_oe", "lof_pLI", "mis_oe", "mis_z", "syn_oe", "syn_z", "cds_length"])
        for row in rows:
            if row.get("mane_select") != "true" or not row.get("gene_id", "").startswith("ENSG"):
                continue
            if row["gene"] in seen:
                continue
            seen.add(row["gene"])
            w.writerow([
                row["gene"], row["transcript"], row["lof.oe"], row["lof.pLI"],
                row["mis.oe"], row["mis.z_score"], row["syn.oe"], row["syn.z_score"], row["cds_length"],
            ])


def ligand_identity() -> None:
    pub = Chem.MolFromMolBlock((RAW / "mavacamten.sdf").read_text())
    xb2 = Chem.MolFromMolFile(str(RAW / "pdb" / "XB2.sdf"))
    pub_smi = Chem.MolToSmiles(pub, True)
    xb2_smi = Chem.MolToSmiles(xb2, True)
    pub_key = Chem.MolToInchiKey(pub)
    xb2_key = Chem.MolToInchiKey(xb2)
    (TAB / "ligand_identity.tsv").write_text(
        "field\tpubchem_cid_117761397\trcsb_XB2\n"
        f"canonical_isomeric_smiles\t{pub_smi}\t{xb2_smi}\n"
        f"inchikey\t{pub_key}\t{xb2_key}\n"
        f"formula\t{rdMolDescriptors.CalcMolFormula(pub)}\t{rdMolDescriptors.CalcMolFormula(xb2)}\n"
        f"exact_mass\t{Descriptors.ExactMolWt(pub):.6f}\t{Descriptors.ExactMolWt(xb2):.6f}\n"
        f"chiral_centers\t{Chem.FindMolChiralCenters(pub, includeUnassigned=True)}\t{Chem.FindMolChiralCenters(xb2, includeUnassigned=True)}\n"
        f"smiles_equal\t{pub_smi == xb2_smi}\t\n"
        f"inchikey_equal\t{pub_key == xb2_key}\t\n"
    )


def atom_records(path: Path) -> list[dict]:
    lines = path.read_text(errors="replace").splitlines()
    i = 0
    while i < len(lines):
        if lines[i].strip() == "loop_":
            j = i + 1
            cols = []
            while j < len(lines) and lines[j].startswith("_"):
                cols.append(lines[j].strip())
                j += 1
            if any(c.startswith("_atom_site.") for c in cols):
                names = [c.split(".")[-1] for c in cols]
                idx = {n: k for k, n in enumerate(names)}
                recs = []
                while j < len(lines) and lines[j].strip() and not lines[j].startswith(("loop_", "#", "_")):
                    r = tokenize(lines[j])
                    j += 1
                    if len(r) < len(cols) or r[idx["type_symbol"]] == "H":
                        continue
                    if r[idx["label_alt_id"]] not in {".", "A"}:
                        continue
                    seq = r[idx["label_seq_id"]]
                    recs.append(
                        {
                            "atom": r[idx["label_atom_id"]],
                            "comp": r[idx["label_comp_id"]],
                            "res": int(seq) if seq.isdigit() else -1,
                            "chain": r[idx["auth_asym_id"]],
                            "group": r[idx["group_PDB"]],
                            "xyz": np.array([float(r[idx["Cartn_x"]]), float(r[idx["Cartn_y"]]), float(r[idx["Cartn_z"]])], dtype=float),
                        }
                    )
                return recs
            i = j
        else:
            i += 1
    raise RuntimeError(f"no atom_site in {path}")


def entity_seq(path: Path, entity_id: str = "1") -> str:
    lines = path.read_text(errors="replace").splitlines()
    i = 0
    seq = []
    aa = {
        "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
        "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
        "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "MSE": "M", "M3L": "K",
    }
    while i < len(lines):
        if lines[i].strip() == "loop_":
            j = i + 1
            cols = []
            while j < len(lines) and lines[j].startswith("_"):
                cols.append(lines[j].strip())
                j += 1
            if cols and cols[0].startswith("_entity_poly_seq."):
                names = [c.split(".")[-1] for c in cols]
                while j < len(lines) and lines[j].strip() and not lines[j].startswith(("loop_", "#", "_")):
                    rec = dict(zip(names, tokenize(lines[j])))
                    j += 1
                    if rec.get("entity_id") == entity_id:
                        seq.append((int(rec["num"]), rec["mon_id"]))
            i = j
        else:
            i += 1
    seq.sort()
    return "".join(aa.get(m, "X") for _, m in seq)


def contacts(recs, cutoff=4.5):
    lig = [a for a in recs if a["comp"] == "XB2"]
    prot = [a for a in recs if a["group"] == "ATOM"]
    best = {}
    for L in lig:
        for P in prot:
            d = float(np.linalg.norm(L["xyz"] - P["xyz"]))
            if d <= cutoff:
                key = (P["chain"], P["res"], P["comp"])
                if d < best.get(key, 1e9):
                    best[key] = d
    return best, len(lig)


def structure_analysis() -> None:
    uni = "".join(
        ln.strip() for ln in (RAW / "P12883.fasta").read_text().splitlines() if not ln.startswith(">")
    )
    # human 9GZ2: sequence starts at UniProt residue 2
    human = entity_seq(RAW / "pdb" / "9GZ2.cif")
    mm = [(i + 2, human[i], uni[i + 1]) for i in range(min(len(human), 850)) if human[i] != uni[i + 1]]
    (TAB / "human_motor_sequence_mismatches.tsv").write_text(
        "uniprot_pos\tstructure_aa\tuniprot_aa\n"
        + "".join(f"{p}\t{a}\t{b}\n" for p, a, b in mm)
        + f"# mismatches_in_first_850_uniprot_positions\t{len(mm)}\n"
    )
    # bovine identity at contact residues
    bov = entity_seq(RAW / "pdb" / "8QYR.cif")
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 1
    aligner.mismatch_score = -1
    aligner.open_gap_score = -2
    aligner.extend_gap_score = -0.5
    aln = aligner.align(bov, uni[: len(bov) + 30])[0]
    mapped = {}
    ident = mm_n = 0
    for (bs, be), (hs, he) in zip(*aln.aligned):
        for k in range(be - bs):
            mapped[bs + k + 1] = hs + k + 1
            if bov[bs + k] == uni[hs + k]:
                ident += 1
            else:
                mm_n += 1
    with (TAB / "bovine_human_pocket_map.tsv").open("w") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["bovine_label", "bovine_aa", "human_uniprot", "human_aa", "identical"])
        for c in sorted(POCKET):
            hp = mapped[c]
            w.writerow([c, bov[c - 1], hp, uni[hp - 1], int(bov[c - 1] == uni[hp - 1])])
    (TAB / "bovine_human_identity.txt").write_text(
        f"aligned_residues\t{ident + mm_n}\nidentities\t{ident}\nmismatches\t{mm_n}\nidentity\t{ident / (ident + mm_n)}\n"
    )
    # contacts per structure, mapped to UniProt for human entries (label_seq + 1)
    # 9GZ* label_seq is entity index starting at UniProt 2, so uniprot = label_seq + 1
    # 9YP9/9YR7 label matched auth and UniProt in the contact scan (label == uniprot)
    offset = {"9GZ1": 1, "9GZ2": 1, "9YP9": 0, "9YR7": 0, "8QYR": 0, "8QYQ": 0}
    lines = ["pdb\tchain\tlabel_seq\tuniprot_pos\tcomp\tmin_dist_A"]
    for pdb in ["8QYR", "8QYQ", "9GZ2", "9GZ1", "9YP9", "9YR7"]:
        best, nlig = contacts(atom_records(RAW / "pdb" / f"{pdb}.cif"))
        for (chain, res, comp), dist in sorted(best.items()):
            up = res + offset[pdb]
            lines.append(f"{pdb}\t{chain}\t{res}\t{up}\t{comp}\t{dist:.3f}")
    (TAB / "xb2_contacts_4p5A.tsv").write_text("\n".join(lines) + "\n")

    # apo vs holo CA RMSD on bovine 8QYP vs 8QYR
    def ca_map(path):
        recs = atom_records(path)
        return {a["res"]: a["xyz"] for a in recs if a["atom"] == "CA" and a["group"] == "ATOM"}

    def kabsch(A, B):
        cA, cB = A.mean(0), B.mean(0)
        H = (A - cA).T @ (B - cB)
        U, _, Vt = np.linalg.svd(H)
        d = np.sign(np.linalg.det(Vt.T @ U.T))
        R = Vt.T @ np.diag([1, 1, d]) @ U.T
        return R, cA, cB

    apo, holo = ca_map(RAW / "pdb" / "8QYP.cif"), ca_map(RAW / "pdb" / "8QYR.cif")
    common = sorted(set(apo) & set(holo))
    core = [i for i in common if i <= 760 and not (400 <= i <= 415)]
    AA = np.vstack([apo[i] for i in core])
    BB = np.vstack([holo[i] for i in core])
    R, cA, cB = kabsch(AA, BB)

    def xform(x):
        return (x - cA) @ R.T + cB

    shifts = [(i, float(np.linalg.norm(xform(apo[i]) - holo[i]))) for i in common if i in apo]
    with (TAB / "apo_holo_ca_shifts.tsv").open("w") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["bovine_label_equals_human_for_pocket", "ca_shift_A", "in_pocket"])
        for i, d in shifts:
            w.writerow([i, f"{d:.4f}", int(i in POCKET)])
    core_rmsd = math.sqrt(sum(d * d for i, d in shifts if i in set(core)) / len(core))
    pocket_shifts = [d for i, d in shifts if i in POCKET]
    # ligand vs ATP site in 8QYR
    recs = atom_records(RAW / "pdb" / "8QYR.cif")
    xb = np.vstack([a["xyz"] for a in recs if a["comp"] == "XB2"])
    atp = [a["xyz"] for a in recs if a["group"] == "ATOM" and 178 <= a["res"] <= 185]
    bef = [a["xyz"] for a in recs if a["comp"] == "BEF"]
    min_atp = min(float(np.linalg.norm(a - b)) for a in xb for b in atp)
    min_bef = min(float(np.linalg.norm(a - b)) for a in xb for b in bef)
    (TAB / "structure_summary.tsv").write_text(
        "metric\tvalue\n"
        f"core_ca_rmsd_8QYP_vs_8QYR\t{core_rmsd:.4f}\n"
        f"median_ca_shift_all\t{float(np.median([d for _, d in shifts])):.4f}\n"
        f"median_ca_shift_pocket\t{float(np.median(pocket_shifts)):.4f}\n"
        f"max_ca_shift_pocket\t{max(pocket_shifts):.4f}\n"
        f"min_heavy_atom_XB2_to_residues_178_185\t{min_atp:.3f}\n"
        f"min_heavy_atom_XB2_to_BEF\t{min_bef:.3f}\n"
        f"bovine_human_identity\t{ident / (ident + mm_n):.6f}\n"
        f"human_9GZ2_mismatches_before_uniprot_850\t{len(mm)}\n"
    )


def figures(plp, blb, vus) -> None:
    # position histogram
    bins = np.arange(1, 2001, 100)  # last bin ends at 2000; protein ends at 1935
    def hist(rows):
        return [sum(b <= r["pos"] <= min(b + 99, PROTEIN_LEN) for r in rows) for b in bins[:-1]]
    fig, ax = plt.subplots(figsize=(10, 4.2))
    x = np.arange(len(bins) - 1)
    width = 0.4
    ax.bar(x - width / 2, hist(plp), width, label=f"HCM P/LP (n={len(plp)})", color="#b22222")
    ax.bar(x + width / 2, [c * (len(plp) / max(len(blb), 1)) for c in hist(blb)], width, label=f"B/LB scaled to P/LP n (raw n={len(blb)})", color="#4c78a8")
    ax.axvspan((85 - 1) / 100, (778) / 100, color="#f4c7c3", alpha=0.35, label="Motor domain 85-778")
    ax.set_xticks(x)
    ax.set_xticklabels([str(int(b)) for b in bins[:-1]], rotation=45, ha="right", fontsize=8)
    ax.set_xlabel("UniProt residue bin start")
    ax.set_ylabel("Missense variants")
    ax.set_title("MYH7 ClinVar missense position")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "myh7_missense_position.png", dpi=140)
    plt.close()

    # GTEx bar of top tissues
    rows = list(csv.DictReader((TAB / "gtex_myh7_tissues.tsv").open(), delimiter="\t"))
    top = rows[:8]
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.barh([r["tissue"] for r in top][::-1], [float(r["MYH7_median_tpm"]) for r in top][::-1], color="#3b6d11")
    ax.set_xlabel("GTEx v8 median TPM")
    ax.set_title("MYH7 median expression")
    fig.tight_layout()
    fig.savefig(FIG / "gtex_myh7_top_tissues.png", dpi=140)
    plt.close()


def main() -> None:
    hcm = load_esummary(RAW / "clinvar_myh7_hcm_esummary.xml")
    ben = load_esummary(RAW / "clinvar_myh7_benign_esummary.xml")
    merged = {r["uid"]: r for r in hcm}
    for r in ben:
        merged.setdefault(r["uid"], r)
    hcm_m, all_m = write_variant_table(hcm, list(merged.values()))
    plp, blb, vus = disease_stats(hcm_m, all_m)
    gtex_and_constraint()
    ligand_identity()
    structure_analysis()
    figures(plp, blb, vus)
    print("hcm_records", len(hcm), "benign_query_records", len(ben))
    print("hcm_missense", len(hcm_m), "all_missense", len(all_m))
    print("PLP", len(plp), "BLB", len(blb), "VUS", len(vus))
    print("wrote tables to", TAB)


if __name__ == "__main__":
    main()
