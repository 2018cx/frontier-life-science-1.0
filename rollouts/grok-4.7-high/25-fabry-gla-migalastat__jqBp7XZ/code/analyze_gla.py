#!/usr/bin/env python3
"""Rebuild GLA-Fabry and GLA-migalastat evidence from UniProt, ClinVar, PDB, PubChem."""
import gzip, json, math, re, os
from collections import Counter, defaultdict

OUT = "/app/analysis"
os.makedirs(OUT + "/tables", exist_ok=True)
os.makedirs(OUT + "/logs", exist_ok=True)

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M",
}
AA3_TITLE = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
    "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
    "Tyr": "Y", "Val": "V", "Ter": "*",
}

uni = json.load(open("/app/data/raw/uniprot_P06280.json"))
SEQ = uni["sequence"]["value"]
assert len(SEQ) == 429

def parse_cif_atoms(path):
    raw = gzip.open(path, "rt", errors="replace").read().splitlines()
    i = 0
    rows = []
    while i < len(raw):
        if raw[i].strip() == "loop_":
            j = i + 1
            cols = []
            while j < len(raw) and raw[j].startswith("_"):
                cols.append(raw[j].strip())
                j += 1
            if any(c.startswith("_atom_site.") for c in cols):
                while j < len(raw) and raw[j].strip() and not raw[j].startswith(("#", "loop_", "_")):
                    line = raw[j]
                    toks, k = [], 0
                    while k < len(line):
                        if line[k].isspace():
                            k += 1
                            continue
                        if line[k] in "'\"":
                            q = line[k]
                            k += 1
                            s = ""
                            while k < len(line) and line[k] != q:
                                s += line[k]
                                k += 1
                            k += 1
                            toks.append(s)
                        else:
                            s = ""
                            while k < len(line) and not line[k].isspace():
                                s += line[k]
                                k += 1
                            toks.append(s)
                    if len(toks) == len(cols):
                        rows.append(dict(zip([c.split(".")[-1] for c in cols], toks)))
                    j += 1
                return rows
        i += 1
    return rows

def load_protein(path, chain="A"):
    rows = parse_cif_atoms(path)
    prot = []
    het = []
    for r in rows:
        if r.get("label_alt_id") not in (".", "?", "A", None, ""):
            continue
        try:
            x, y, z = float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"])
        except Exception:
            continue
        # auth_seq_id is UniProt numbering in these depositions (LEU auth 32 = mature N-terminus).
        # label_seq_id is the entity sequence starting at 1.
        auth = int(float(r["auth_seq_id"])) if r.get("auth_seq_id") not in (".", "?") else None
        rec = {
            "group": r["group_PDB"],
            "atom": r["label_atom_id"],
            "comp": r["label_comp_id"],
            "asym": r["label_asym_id"],
            "auth_asym": r.get("auth_asym_id"),
            "seq": auth,  # UniProt residue number
            "xyz": (x, y, z),
            "elem": r.get("type_symbol"),
            "b": float(r["B_iso_or_equiv"]) if r.get("B_iso_or_equiv") not in (".", "?", None) else None,
            "occ": float(r["occupancy"]) if r.get("occupancy") not in (".", "?", None) else None,
        }
        rec["label_seq"] = int(float(r["label_seq_id"])) if r.get("label_seq_id") not in (".", "?") else None
        if r["group_PDB"] == "ATOM" and r["label_asym_id"] == chain:
            prot.append(rec)
        elif r["group_PDB"] == "HETATM" and r["label_comp_id"] not in ("HOH", "WAT"):
            het.append(rec)
    return prot, het, rows

def ca_map(prot):
    cas = {}
    for a in prot:
        if a["atom"] == "CA" and a["seq"] is not None:
            cas[a["seq"]] = a
    return cas

def dist(a, b):
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))

def heavy(atoms):
    return [a for a in atoms if a["elem"] not in ("H", "D")]

# ---------- structures ----------
structs = {}
for pid in ["3S5Y", "3TV8", "3HG3", "3GXP", "3S5Z"]:
    prot, het, rows = load_protein(f"/app/data/raw/pdb/{pid}.cif.gz", "A")
    structs[pid] = {"prot": prot, "het": het}
    cas = ca_map(prot)
    # reconstruct sequence from auth order
    seq_auth = []
    for n in sorted(cas):
        seq_auth.append(AA3.get(cas[n]["comp"], "X"))
    seq_auth = "".join(seq_auth)
    # locate in full uniprot
    # allow mismatches
    best = None
    for off in range(0, len(SEQ) - 20):
        # compare overlapping
        pass
    # sliding identity
    L = len(seq_auth)
    best_i, best_id = 0, -1
    for i in range(0, len(SEQ) - L + 1):
        ident = sum(a == b for a, b in zip(seq_auth, SEQ[i:i+L]))
        if ident > best_id:
            best_id, best_i = ident, i
    print(f"{pid} chainA CA {L} best_offset_0based {best_i} identity {best_id}/{L} first {seq_auth[:12]} uniprot {SEQ[best_i:best_i+12]}")
    structs[pid]["offset"] = best_i
    # auth_seq_id is already the UniProt residue number
    structs[pid]["unp_of_auth"] = lambda auth, off=best_i: auth

# DGJ contacts in 3S5Y chain A (ligand asym H based on earlier, auth A)
def ligand_atoms(het, comp, near_chain_atoms, cutoff=8):
    cands = [a for a in het if a["comp"] == comp]
    # group by asym+seq
    groups = defaultdict(list)
    for a in cands:
        groups[(a["asym"], a["seq"])].append(a)
    # choose group closest to protein
    best, bestd = None, 1e9
    prot_xyz = [a["xyz"] for a in near_chain_atoms if a["elem"] != "H"]
    for k, ats in groups.items():
        # min dist
        md = min(dist(a["xyz"], p) for a in ats for p in prot_xyz[::5])
        if md < bestd:
            bestd, best = md, k
    return groups[best], best, bestd

contacts_report = {}
for pid in ["3S5Y", "3TV8"]:
    prot = structs[pid]["prot"]
    het = structs[pid]["het"]
    lig, key, md = ligand_atoms(het, "DGJ", prot)
    print(pid, "DGJ group", key, "min approx", round(md, 2), "natoms", len(lig))
    # residue contacts: min heavy-heavy
    by_res = defaultdict(list)
    for a in prot:
        if a["elem"] == "H":
            continue
        by_res[a["seq"]].append(a)
    lig_h = [a for a in lig if a["elem"] != "H"]
    res_contacts = []
    for seqn, ats in by_res.items():
        mind = 1e9
        pairs = []
        for la in lig_h:
            for pa in ats:
                d = dist(la["xyz"], pa["xyz"])
                if d < mind:
                    mind = d
                if d <= 4.0:
                    pairs.append((round(d, 2), la["atom"], pa["atom"], pa["comp"]))
        if mind <= 5.0:
            unp = structs[pid]["unp_of_auth"](seqn)
            pairs.sort()
            res_contacts.append({
                "auth": seqn,
                "uniprot": unp,
                "aa": SEQ[unp-1],
                "comp": ats[0]["comp"],
                "min_dist": round(mind, 3),
                "n_pairs_le_4A": len(pairs),
                "closest": pairs[:6],
            })
    res_contacts.sort(key=lambda r: r["min_dist"])
    contacts_report[pid] = res_contacts
    print(pid, "residues <=5A", len(res_contacts))
    for c in res_contacts:
        if c["min_dist"] <= 4.0:
            print(f"  {c['aa']}{c['uniprot']} (auth {c['auth']}) min {c['min_dist']} n4 {c['n_pairs_le_4A']} {c['closest'][:3]}")

json.dump(contacts_report, open(OUT+"/tables/dgj_contacts.json","w"), indent=2)

# product ligand alpha-Gal in 3GXP
prot = structs["3GXP"]["prot"]
het = structs["3GXP"]["het"]
lig, key, md = ligand_atoms(het, "GLA", prot)
print("3GXP alpha-Gal group", key, "min", round(md,2))
by_res = defaultdict(list)
for a in prot:
    if a["elem"] != "H":
        by_res[a["seq"]].append(a)
lig_h = [a for a in lig if a["elem"] != "H"]
gal_contacts = []
for seqn, ats in by_res.items():
    mind = min(dist(la["xyz"], pa["xyz"]) for la in lig_h for pa in ats)
    if mind <= 4.0:
        unp = structs["3GXP"]["unp_of_auth"](seqn)
        gal_contacts.append((round(mind,3), SEQ[unp-1], unp, ats[0]["comp"]))
gal_contacts.sort()
print("3GXP GLA sugar <=4A", gal_contacts)
json.dump(gal_contacts, open(OUT+"/tables/agal_product_contacts.json","w"))

# ---------- conformational comparison 3S5Y (DGJ) vs 3HG3 (no DGJ) ----------
def ca_by_uniprot(pid):
    cas = ca_map(structs[pid]["prot"])
    off_fn = structs[pid]["unp_of_auth"]
    return {off_fn(n): a["xyz"] for n, a in cas.items()}

A = ca_by_uniprot("3S5Y")
B = ca_by_uniprot("3HG3")
common = sorted(set(A) & set(B))
# Kabsch
import numpy as np
P = np.array([A[i] for i in common], float)
Q = np.array([B[i] for i in common], float)
def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    P0, Q0 = P - pc, Q - qc
    C = P0.T @ Q0
    V, S, Wt = np.linalg.svd(C)
    d = np.sign(np.linalg.det(V @ Wt))
    D = np.diag([1, 1, d])
    U = V @ D @ Wt
    return U, pc, qc

U, pc, qc = kabsch(P, Q)
Q_aln = (Q - qc) @ U.T + pc
rms = np.sqrt(((P - Q_aln) ** 2).sum(1).mean())
per = np.sqrt(((P - Q_aln) ** 2).sum(1))
print(f"CA RMSD 3S5Y vs 3HG3 over {len(common)} residues: {rms:.3f} A")
# pocket residues from 3S5Y contacts <=4.5
pocket = [c["uniprot"] for c in contacts_report["3S5Y"] if c["min_dist"] <= 4.5]
idx = {r: i for i, r in enumerate(common)}
pocket_rms = [float(per[idx[r]]) for r in pocket if r in idx]
print("pocket residues", pocket)
print(f"pocket mean CA shift {np.mean(pocket_rms):.3f} median {np.median(pocket_rms):.3f} max {np.max(pocket_rms):.3f}")
# top shifts
order = np.argsort(-per)
print("largest CA shifts:")
shifts = []
for i in order[:25]:
    if not (1 <= common[i] <= len(SEQ)):
        continue
    shifts.append({"uniprot": common[i], "aa": SEQ[common[i]-1], "shift": round(float(per[i]), 3)})
    print(f"  {SEQ[common[i]-1]}{common[i]} {per[i]:.2f}")
# active site
for res in [170, 231]:
    if res in idx:
        print(f"active site {SEQ[res-1]}{res} shift {per[idx[res]]:.3f}")
json.dump({
    "n": len(common),
    "rmsd": float(rms),
    "pocket": pocket,
    "pocket_shifts": {str(r): round(float(per[idx[r]]), 3) for r in pocket if r in idx},
    "top_shifts": shifts,
    "active_site_shifts": {str(r): round(float(per[idx[r]]), 3) for r in (170, 231) if r in idx},
}, open(OUT+"/tables/conformational_3S5Y_vs_3HG3.json","w"), indent=2)

# sidechain RMSD for pocket residues (all heavy atoms) after same transform
def heavy_by_res(pid):
    fn = structs[pid]["unp_of_auth"]
    d = defaultdict(list)
    for a in structs[pid]["prot"]:
        if a["elem"] == "H" or a["seq"] is None:
            continue
        d[fn(a["seq"])].append((a["atom"], a["xyz"]))
    return d
HA = heavy_by_res("3S5Y")
HB = heavy_by_res("3HG3")
# transform 3HG3 coords
sc_rows = []
for r in pocket:
    if r not in HA or r not in HB:
        continue
    mb = {atom: xyz for atom, xyz in HB[r]}
    ma = {atom: xyz for atom, xyz in HA[r]}
    common_atoms = [a for a in ma if a in mb and a != "CA"]
    if not common_atoms:
        continue
    ds = []
    for a in common_atoms:
        q = np.array(mb[a])
        q2 = (q - qc) @ U.T + pc
        ds.append(np.linalg.norm(q2 - np.array(ma[a])))
    sc_rows.append({"uniprot": r, "aa": SEQ[r-1], "n_atoms": len(common_atoms), "mean_shift": round(float(np.mean(ds)), 3), "max_shift": round(float(np.max(ds)), 3)})
sc_rows.sort(key=lambda x: -x["max_shift"])
print("pocket heavy-atom shifts (non-CA):")
for s in sc_rows:
    print(f"  {s['aa']}{s['uniprot']} mean {s['mean_shift']} max {s['max_shift']} n {s['n_atoms']}")
json.dump(sc_rows, open(OUT+"/tables/pocket_sidechain_shifts.json","w"), indent=2)

# ---------- ClinVar ----------
clin = json.load(open("/app/data/raw/clinvar_esummary.json"))
recs = [r for r in clin if "NM_000169" in (r.get("title") or "")]
missense_re = re.compile(r"^([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$")
nonsense_re = re.compile(r"^([A-Z][a-z]{2})(\d+)(Ter|\*)$")
fs_re = re.compile(r"fs|del|dup|ins", re.I)

def trait_names(r):
    names = []
    g = r.get("germline_classification") or {}
    for ts in g.get("trait_set") or []:
        if ts.get("trait_name"):
            names.append(ts["trait_name"])
    return names

parsed = []
for r in recs:
    title = r["title"]
    m = re.search(r"\(p\.([^)]+)\)", title)
    p = m.group(1) if m else ""
    cm = re.search(r"c\.([0-9_+\-]+[A-Za-z>dupinsdel]+)", title)
    cdna = cm.group(1) if cm else ""
    g = r.get("germline_classification") or {}
    cls = g.get("description") or ""
    review = g.get("review_status") or ""
    stars = 0
    if "practice guideline" in review:
        stars = 4
    elif "expert panel" in review:
        stars = 3
    elif "multiple submitters" in review and "no conflicts" in review:
        stars = 2
    elif "single submitter" in review or "conflicting" in review:
        stars = 1
    traits = trait_names(r)
    fabry = any("fabry" in t.lower() or "alpha-galactosidase" in t.lower() or "gla-related" in t.lower() or "angiokeratoma" in t.lower() for t in traits)
    kind = "other"
    aa_from = aa_to = pos = None
    mm = missense_re.match(p)
    nn = nonsense_re.match(p)
    if mm and AA3_TITLE.get(mm.group(1)) and AA3_TITLE.get(mm.group(3)) and AA3_TITLE[mm.group(3)] != "*":
        kind = "missense"
        aa_from = AA3_TITLE[mm.group(1)]
        aa_to = AA3_TITLE[mm.group(3)]
        pos = int(mm.group(2))
    elif nn:
        kind = "nonsense"
        aa_from = AA3_TITLE.get(nn.group(1))
        aa_to = "*"
        pos = int(nn.group(2))
    elif p and fs_re.search(p):
        kind = "indel_or_fs"
        pm = re.match(r"([A-Z][a-z]{2})(\d+)", p)
        if pm and pm.group(1) in AA3_TITLE:
            aa_from = AA3_TITLE[pm.group(1)]
            pos = int(pm.group(2))
    elif re.match(r"c\.[0-9]+[+-]", cdna) or (cdna and not p):
        kind = "noncoding_or_splice_or_silent"
    parsed.append({
        "uid": r["uid"], "accession": r.get("accession"), "title": title, "p": p, "cdna": cdna,
        "cls": cls, "review": review, "stars": stars, "traits": traits, "fabry_trait": fabry,
        "kind": kind, "aa_from": aa_from, "aa_to": aa_to, "pos": pos,
    })

# sequence check
bad = []
for rec in parsed:
    if rec["pos"] and rec["aa_from"] and rec["aa_from"] != "*":
        if not (1 <= rec["pos"] <= len(SEQ)) or SEQ[rec["pos"]-1] != rec["aa_from"]:
            bad.append((rec["pos"], rec["aa_from"], rec["p"], rec["title"][:80]))
print("sequence mismatches", len(bad))
print(Counter((b["aa_from"], SEQ[b["pos"]-1] if 1<=b["pos"]<=429 else None, b["pos"], b["p"]) for b in bad).most_common(15))

# collapse missense to unique ref/alt/pos, strongest classification
rank = {
    "Pathogenic": 5, "Pathogenic/Likely pathogenic": 4, "Likely pathogenic": 3,
    "Conflicting classifications of pathogenicity": 2,
    "Uncertain significance": 1, "Likely benign": 0, "Benign/Likely benign": 0, "Benign": 0,
}
PATH_SET = {"Pathogenic", "Pathogenic/Likely pathogenic", "Likely pathogenic"}
BENIGN_SET = {"Benign", "Likely benign", "Benign/Likely benign"}

by_var = {}
for rec in parsed:
    if rec["kind"] != "missense" or not rec["pos"]:
        continue
    if not (1 <= rec["pos"] <= len(SEQ)) or rec["aa_from"] != SEQ[rec["pos"]-1]:
        continue
    key = (rec["pos"], rec["aa_from"], rec["aa_to"])
    prev = by_var.get(key)
    if prev is None or rank.get(rec["cls"], -1) > rank.get(prev["cls"], -1) or (
        rank.get(rec["cls"], -1) == rank.get(prev["cls"], -1) and rec["stars"] > prev["stars"]
    ):
        by_var[key] = rec

vars_ = list(by_var.values())
print("unique in-frame missense matching sequence", len(vars_))
print(Counter(v["cls"] for v in vars_))
print("fabry trait among P/LP", sum(1 for v in vars_ if v["cls"] in PATH_SET and v["fabry_trait"]), "of", sum(1 for v in vars_ if v["cls"] in PATH_SET))

# active site and pocket distances using CA of 3S5Y
cas = {}
for n, a in ca_map(structs["3S5Y"]["prot"]).items():
    cas[structs["3S5Y"]["unp_of_auth"](n)] = a["xyz"]
# ligand centroid
lig, key, md = ligand_atoms(structs["3S5Y"]["het"], "DGJ", structs["3S5Y"]["prot"])
lig_h = [a["xyz"] for a in lig if a["elem"] != "H"]
centroid = tuple(sum(p[i] for p in lig_h)/len(lig_h) for i in range(3))
print("DGJ centroid", centroid)

def ca_dist_to_ligand(unp):
    if unp not in cas:
        return None
    return min(dist(cas[unp], p) for p in lig_h)

def min_sidechain_possible(unp):
    # CA distance minus ~3.5 as a loose bound; we use actual CA
    return ca_dist_to_ligand(unp)

# catalytic
print("D170 CA-ligand min", ca_dist_to_ligand(170))
print("D231 CA-ligand min", ca_dist_to_ligand(231))

# classify positions
pocket_set = set(c["uniprot"] for c in contacts_report["3S5Y"] if c["min_dist"] <= 4.0)
near_set = set(c["uniprot"] for c in contacts_report["3S5Y"] if c["min_dist"] <= 5.0)
active = {170, 231}

def bucket(unp):
    d = ca_dist_to_ligand(unp)
    if unp in active:
        return "catalytic"
    if unp in pocket_set:
        return "direct_contact_4A"
    if unp in near_set:
        return "shell_5A"
    if d is None:
        return "unresolved"
    if d <= 10:
        return "ca_within_10A"
    if d <= 15:
        return "ca_10_15A"
    return "distal"

# enrichment: pathogenic vs benign missense distance
def summarize(label, subset):
    ds = []
    buckets = Counter()
    for v in subset:
        d = ca_dist_to_ligand(v["pos"])
        if d is None:
            buckets["unresolved"] += 1
            continue
        ds.append(d)
        buckets[bucket(v["pos"])] += 1
    if not ds:
        print(label, "empty")
        return
    ds_sorted = sorted(ds)
    med = ds_sorted[len(ds_sorted)//2]
    print(f"{label} n={len(subset)} withCA={len(ds)} medianCA-DGJ={med:.2f} mean={sum(ds)/len(ds):.2f} frac_CA<=10A={sum(d<=10 for d in ds)/len(ds):.3f} frac_CA<=15={sum(d<=15 for d in ds)/len(ds):.3f}")
    print("   buckets", dict(buckets))

path_m = [v for v in vars_ if v["cls"] in PATH_SET]
ben_m = [v for v in vars_ if v["cls"] in BENIGN_SET]
vus_m = [v for v in vars_ if v["cls"] == "Uncertain significance"]
conf_m = [v for v in vars_ if "Conflicting" in v["cls"]]
# also high-confidence: stars>=2
path_hi = [v for v in path_m if v["stars"] >= 2]
ben_hi = [v for v in ben_m if v["stars"] >= 2]
print("--- distance summaries ---")
summarize("P/LP missense", path_m)
summarize("P/LP stars>=2", path_hi)
summarize("B/LB missense", ben_m)
summarize("B/LB stars>=2", ben_hi)
summarize("VUS", vus_m)

# Mann-Whitney
def mw_u(x, y):
    # two-sided Mann-Whitney via rank, normal approximation with tie correction
    x = list(x); y = list(y)
    n1, n2 = len(x), len(y)
    allv = [(v, 0) for v in x] + [(v, 1) for v in y]
    allv.sort()
    # ranks
    ranks = [0]*len(allv)
    i = 0
    tie_term = 0
    while i < len(allv):
        j = i
        while j < len(allv) and allv[j][0] == allv[i][0]:
            j += 1
        # average rank i+1 .. j
        avg = (i+1 + j)/2
        for k in range(i, j):
            ranks[k] = avg
        t = j - i
        if t > 1:
            tie_term += t**3 - t
        i = j
    R1 = sum(ranks[k] for k in range(len(allv)) if allv[k][1]==0)
    U1 = R1 - n1*(n1+1)/2
    U2 = n1*n2 - U1
    U = min(U1, U2)
    mu = n1*n2/2
    sigma = math.sqrt(n1*n2/12 * ((n1+n2+1) - tie_term/((n1+n2)*(n1+n2-1))))
    z = (U - mu) / sigma if sigma else 0
    # two-sided p from erfc
    p = math.erfc(abs(z)/math.sqrt(2))
    return U1, z, p

dx = [ca_dist_to_ligand(v["pos"]) for v in path_m]
dy = [ca_dist_to_ligand(v["pos"]) for v in ben_m]
dx = [d for d in dx if d is not None]
dy = [d for d in dy if d is not None]
U, z, p = mw_u(dx, dy)
print(f"MW P/LP vs B/LB CA-DGJ: U={U:.1f} z={z:.2f} p={p:.3e} n1={len(dx)} n2={len(dy)}")

# permutation: mean difference
import random
random.seed(1)
obs = sum(dx)/len(dx) - sum(dy)/len(dy)
pool = dx + dy
n1 = len(dx)
count = 0
Nperm = 10000
for _ in range(Nperm):
    random.shuffle(pool)
    diff = sum(pool[:n1])/n1 - sum(pool[n1:])/(len(pool)-n1)
    if abs(diff) >= abs(obs):
        count += 1
print(f"perm mean diff PminusB={obs:.3f} p~{(count+1)/(Nperm+1):.4f}")

# position-level: unique positions, not alleles (avoid double counting hotspots)
def pos_class(subset):
    return set(v["pos"] for v in subset)
# a position is pathogenic if any P/LP allele, benign if any B/LB and no P/LP
pos_path = pos_class(path_m)
pos_ben = pos_class(ben_m) - pos_path
print("unique P/LP positions", len(pos_path), "unique benign-only positions", len(pos_ben))
dxp = [ca_dist_to_ligand(p) for p in pos_path]
dyp = [ca_dist_to_ligand(p) for p in pos_ben]
dxp = [d for d in dxp if d]; dyp=[d for d in dyp if d]
print(f"pos median P {sorted(dxp)[len(dxp)//2]:.2f} B {sorted(dyp)[len(dyp)//2]:.2f}")
U,z,p = mw_u(dxp, dyp)
print(f"MW positions z={z:.2f} p={p:.3e}")

# catalytic residue variants
print("--- variants at catalytic / contact residues ---")
for v in sorted(vars_, key=lambda v: (v["pos"], v["aa_to"])):
    if v["pos"] in pocket_set or v["pos"] in active:
        if v["cls"] in PATH_SET or v["cls"] in BENIGN_SET or "Conflicting" in v["cls"]:
            print(f"  {v['aa_from']}{v['pos']}{v['aa_to']} {v['cls']} stars={v['stars']} fabry={v['fabry_trait']} {v['traits'][:2]}")

# nonsense / frameshift burden
print("variant kinds", Counter(r["kind"] for r in parsed))
print("P/LP by kind", Counter(r["kind"] for r in parsed if r["cls"] in PATH_SET))
print("B/LB by kind", Counter(r["kind"] for r in parsed if r["cls"] in BENIGN_SET))

# nonsense positions among P/LP
nons = [r for r in parsed if r["kind"]=="nonsense" and r["cls"] in PATH_SET and r["pos"] and r["aa_from"]==SEQ[r["pos"]-1]]
print("P/LP nonsense unique pos", len(set(r["pos"] for r in nons)), "records", len(nons))
# early vs late
early = sum(1 for p in set(r["pos"] for r in nons) if p < 350)
print("nonsense pos <350", early, "of", len(set(r["pos"] for r in nons)))

# signal peptide vs mature
sig = range(1, 32)
mat = range(32, 430)
print("P/LP missense in signal", sum(1 for v in path_m if v["pos"]<=31), "mature", sum(1 for v in path_m if v["pos"]>=32))

# trait specificity
print("trait counter P/LP missense")
tc = Counter()
for v in path_m:
    for t in v["traits"] or ["none"]:
        tc[t]+=1
print(tc.most_common(12))

# review status
print("review P/LP missense", Counter(v["review"] for v in path_m))
print("review B/LB", Counter(v["review"] for v in ben_m))

# save variant table
for v in vars_:
    v["ca_dist_dgj"] = None if ca_dist_to_ligand(v["pos"]) is None else round(ca_dist_to_ligand(v["pos"]), 3)
    v["struct_bucket"] = bucket(v["pos"])
json.dump(vars_, open(OUT+"/tables/missense_variants.json","w"))

# histogram bins
def hist(subset, bins=(0,5,8,10,12,15,20,30,50)):
    ds = [ca_dist_to_ligand(v["pos"]) for v in subset]
    ds = [d for d in ds if d is not None]
    out = []
    for a,b in zip(bins, bins[1:]):
        out.append(((a,b), sum(a <= d < b for d in ds)))
    return out, len(ds)
print("hist P", hist(path_m))
print("hist B", hist(ben_m))

# controls: disulfide cysteines
disulf = [(52,94),(56,63),(142,172),(202,223),(378,382)]
cys = set(a for p in disulf for a in p)
print("disulfide cys", sorted(cys))
print("P/LP missense at disulfide cys", [(v["aa_from"], v["pos"], v["aa_to"], v["cls"]) for v in path_m if v["pos"] in cys])

# glycosylation
glyc = {139,192,215}
print("P/LP at N-glyc", [(v["pos"], v["aa_to"], v["cls"]) for v in path_m if v["pos"] in glyc])

# fraction of mature residues that are P/LP positions vs pocket enrichment
mature_pos = list(range(32, 430))
resolved = [p for p in mature_pos if p in cas]
n_res = len(resolved)
n_path_pos = len([p for p in pos_path if p in cas])
n_pock = len([p for p in pocket_set if p in cas])
n_path_pock = len([p for p in pos_path if p in pocket_set])
# hypergeometric
def log_c(n, k):
    if k < 0 or k > n: return float("-inf")
    s = 0
    for i in range(k):
        s += math.log(n-i) - math.log(i+1)
    return s
def hyper_p_ge(k, K, n, N):
    # P(X>=k)
    # sum C(K,i)*C(N-K, n-i)/C(N,n)
    # use log
    denom = log_c(N, n)
    p = 0
    for i in range(k, min(K, n)+1):
        p += math.exp(log_c(K, i) + log_c(N-K, n-i) - denom)
    return p
print(f"resolved mature {n_res} P/LP positions {n_path_pos} pocket4A {n_pock} overlap {n_path_pock}")
print("hypergeom p", hyper_p_ge(n_path_pock, n_pock, n_path_pos, n_res))
# also shell 5A
shell = near_set
n_shell = len([p for p in shell if p in cas])
n_ov = len([p for p in pos_path if p in shell])
print(f"shell5 {n_shell} overlap {n_ov} p {hyper_p_ge(n_ov, n_shell, n_path_pos, n_res)}")

# benign overlap
n_ben_pos = len([p for p in pos_ben if p in cas])
n_ben_pock = len([p for p in pos_ben if p in pocket_set])
print(f"benign positions resolved {n_ben_pos} in pocket {n_ben_pock}")

# save summary numbers
summary = {
    "seq_len": len(SEQ),
    "n_clinvar_nm000169": len(recs),
    "unique_missense": len(vars_),
    "class_counts": Counter(v["cls"] for v in vars_),
    "rmsd_3S5Y_3HG3": float(rms),
    "pocket_4A": sorted(pocket_set),
    "hyper_pocket": hyper_p_ge(n_path_pock, n_pock, n_path_pos, n_res),
    "n_path_pos": n_path_pos,
    "n_pocket": n_pock,
    "n_overlap": n_path_pock,
    "n_resolved": n_res,
}
# Counter not serializable
summary["class_counts"] = dict(summary["class_counts"])
json.dump(summary, open(OUT+"/tables/summary_stats.json","w"), indent=2)
print("DONE")
