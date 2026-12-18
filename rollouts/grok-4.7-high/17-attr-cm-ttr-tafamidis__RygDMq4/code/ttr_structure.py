#!/usr/bin/env python3
"""Structural analysis of TTR tetramer and tafamidis (CCD 3MI) binding."""
import gzip, json, math
from collections import defaultdict
import numpy as np
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

RAW = "/app/data/raw"
OUT = "/app/analysis/tables"

def load_cif(pid):
    path = f"/tmp/{pid}.cif"
    open(path, "w").write(gzip.open(f"{RAW}/{pid}.cif.gz", "rt").read())
    return path

def frac_to_orth(cell):
    a, b, c, alpha, beta, gamma = cell
    alpha, beta, gamma = map(math.radians, (alpha, beta, gamma))
    cos_a, cos_b, cos_g = math.cos(alpha), math.cos(beta), math.cos(gamma)
    sin_g = math.sin(gamma)
    vol = a * b * c * math.sqrt(
        1 - cos_a**2 - cos_b**2 - cos_g**2 + 2 * cos_a * cos_b * cos_g
    )
    M = np.array([
        [a, b * cos_g, c * cos_b],
        [0, b * sin_g, c * (cos_a - cos_b * cos_g) / sin_g],
        [0, 0, vol / (a * b * sin_g)],
    ])
    return M

def parse_oper(path):
    d = MMCIF2Dict(path)
    # cell
    def first(name):
        v = d[name]
        if isinstance(v, list):
            v = v[0]
        return v
    cell = (
        float(first("_cell.length_a")),
        float(first("_cell.length_b")),
        float(first("_cell.length_c")),
        float(first("_cell.angle_alpha")),
        float(first("_cell.angle_beta")),
        float(first("_cell.angle_gamma")),
    )
    ids = d["_pdbx_struct_oper_list.id"]
    if isinstance(ids, str):
        ids = [ids]
    ops = {}
    def col(name):
        v = d[name]
        return [v] if isinstance(v, str) else list(v)
    m11 = col("_pdbx_struct_oper_list.matrix[1][1]")
    m12 = col("_pdbx_struct_oper_list.matrix[1][2]")
    m13 = col("_pdbx_struct_oper_list.matrix[1][3]")
    v1 = col("_pdbx_struct_oper_list.vector[1]")
    m21 = col("_pdbx_struct_oper_list.matrix[2][1]")
    m22 = col("_pdbx_struct_oper_list.matrix[2][2]")
    m23 = col("_pdbx_struct_oper_list.matrix[2][3]")
    v2 = col("_pdbx_struct_oper_list.vector[2]")
    m31 = col("_pdbx_struct_oper_list.matrix[3][1]")
    m32 = col("_pdbx_struct_oper_list.matrix[3][2]")
    m33 = col("_pdbx_struct_oper_list.matrix[3][3]")
    v3 = col("_pdbx_struct_oper_list.vector[3]")
    for i, oid in enumerate(ids):
        R = np.array([
            [float(m11[i]), float(m12[i]), float(m13[i])],
            [float(m21[i]), float(m22[i]), float(m23[i])],
            [float(m31[i]), float(m32[i]), float(m33[i])],
        ])
        t = np.array([float(v1[i]), float(v2[i]), float(v3[i])])
        ops[str(oid)] = (R, t)
    # assembly expression
    expr = first("_pdbx_struct_assembly_gen.oper_expression")
    olig = first("_pdbx_struct_assembly.oligomeric_details")
    return cell, ops, expr, olig

VDW = {
    "H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80,
    "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98, "SE": 1.90,
}

def elem(atom):
    e = (atom.element or "").upper()
    if not e:
        e = atom.get_name()[0]
    return e

def radius(atom):
    return VDW.get(elem(atom), 1.70)

def collect_atoms(model, chains, ops, Mfrac, op_ids, heavy_only=True, ligands=None):
    """Return list of dicts for assembly atoms."""
    out = []
    for opid in op_ids:
        R, t = ops[opid]
        for ch in model:
            if chains and ch.id not in chains:
                continue
            for res in ch.get_residues():
                is_het = res.id[0] != " "
                if ligands is not None:
                    if is_het and res.resname not in ligands:
                        continue
                    if not is_het and "POLY" not in ligands:
                        continue
                for atom in res.get_atoms():
                    if heavy_only and elem(atom) == "H":
                        continue
                    xyz = atom.get_vector().get_array()
                    # cartesian -> fractional
                    frac = np.linalg.solve(Mfrac, xyz)
                    frac2 = R @ frac + t
                    cart = Mfrac @ frac2
                    out.append({
                        "op": opid,
                        "chain": ch.id,
                        "resname": res.resname,
                        "resseq": res.id[1],
                        "icode": res.id[2],
                        "het": is_het,
                        "atom": atom.get_name(),
                        "elem": elem(atom),
                        "xyz": cart,
                        "r": radius(atom),
                        "bfactor": atom.get_bfactor(),
                        "occ": atom.get_occupancy(),
                    })
    return out

def sasa_points(atoms, probe=1.4, n_sphere=92):
    """Lee-Richards-like Monte Carlo / Fibonacci sphere occlusion SASA.
    Returns per-atom accessible area.
    """
    # Fibonacci sphere
    pts = []
    ga = math.pi * (3 - math.sqrt(5))
    for i in range(n_sphere):
        y = 1 - (i / (n_sphere - 1)) * 2
        r = math.sqrt(max(0, 1 - y * y))
        theta = ga * i
        pts.append(np.array([math.cos(theta) * r, y, math.sin(theta) * r]))
    pts = np.array(pts)
    xyz = np.stack([a["xyz"] for a in atoms])
    rad = np.array([a["r"] + probe for a in atoms])
    n = len(atoms)
    # neighbor lists
    neigh = [[] for _ in range(n)]
    # grid
    cutoff_max = float(rad.max() * 2 + 0.1)
    # brute for n~4000 is ok if we use scipy cdist in chunks? n=5000 n^2 is 25e6 fine
    from scipy.spatial import cKDTree
    tree = cKDTree(xyz)
    pairs = tree.query_pairs(r=cutoff_max)
    for i, j in pairs:
        if np.linalg.norm(xyz[i] - xyz[j]) < rad[i] + rad[j]:
            neigh[i].append(j)
            neigh[j].append(i)
    areas = np.zeros(n)
    for i in range(n):
        Ri = rad[i]
        center = xyz[i]
        samples = center + pts * Ri
        free = 0
        js = neigh[i]
        if not js:
            areas[i] = 4 * math.pi * Ri * Ri
            continue
        nxyz = xyz[js]
        nrad2 = rad[js] ** 2
        for s in samples:
            d2 = np.sum((nxyz - s) ** 2, axis=1)
            if np.all(d2 >= nrad2):
                free += 1
        areas[i] = 4 * math.pi * Ri * Ri * (free / n_sphere)
    return areas

def buried(areas_complex, areas_parts, atoms, mask_a, mask_b):
    # BSA = 0.5 * (SASA_A + SASA_B - SASA_AB) but we compute per atom then sum
    # For interface, buried of A = SASA_A_alone - SASA_A_in_complex
    ba = areas_parts["A"] - areas_complex[mask_a]
    bb = areas_parts["B"] - areas_complex[mask_b]
    return float(ba.sum()), float(bb.sum()), float(ba.sum() + bb.sum())

def main():
    results = {}
    # ---- 3TCT tafamidis complex ----
    path = load_cif("3TCT")
    cell, ops, expr, olig = parse_oper(path)
    print("3TCT olig", olig, "expr", expr, "ops", list(ops))
    M = frac_to_orth(cell)
    parser = MMCIFParser(QUIET=True)
    model = parser.get_structure("3TCT", path)[0]
    # protein + 3MI, ops 1 and 2, chains A,B
    atoms = collect_atoms(model, {"A", "B"}, ops, M, ["1", "2"], ligands={"POLY", "3MI"})
    print("assembly atoms", len(atoms))
    # unique chains labels
    labels = sorted(set((a["op"], a["chain"], a["het"], a["resname"]) for a in atoms))
    print("groups", labels)
    # assign subunit id
    # polymer chains: (op, chain) -> subunit
    for a in atoms:
        a["sub"] = f"{a['chain']}{a['op']}"
    subs = sorted(set(a["sub"] for a in atoms if not a["het"]))
    print("subunits", subs)
    ligs = [a for a in atoms if a["resname"] == "3MI"]
    print("3MI atoms", len(ligs), "copies", sorted(set((a["sub"], a["resseq"]) for a in ligs)))

    # contacts ligand-protein within 4.0 A heavy
    contacts = []
    prot = [a for a in atoms if not a["het"]]
    pxyz = np.stack([a["xyz"] for a in prot])
    from scipy.spatial import cKDTree
    tree = cKDTree(pxyz)
    seen = set()
    for lig in ligs:
        idxs = tree.query_ball_point(lig["xyz"], 4.0)
        for i in idxs:
            p = prot[i]
            d = float(np.linalg.norm(lig["xyz"] - p["xyz"]))
            key = (lig["sub"], lig["atom"], p["sub"], p["resseq"], p["resname"], p["atom"])
            if key in seen:
                continue
            seen.add(key)
            contacts.append({
                "lig_sub": lig["sub"], "lig_atom": lig["atom"].strip(),
                "prot_sub": p["sub"], "resseq": int(p["resseq"]), "resname": p["resname"],
                "prot_atom": p["atom"].strip(), "dist": round(d, 3),
                "elem_p": p["elem"], "elem_l": lig["elem"],
            })
    contacts.sort(key=lambda x: (x["lig_sub"], x["dist"]))
    print("contact atom pairs <4A", len(contacts))
    # residue-level min distance per ligand copy
    res_min = {}
    for c in contacts:
        k = (c["lig_sub"], c["prot_sub"], c["resseq"], c["resname"])
        res_min[k] = min(res_min.get(k, 99), c["dist"])
    # hydrogen-bond like: N/O pairs < 3.3
    hb = [c for c in contacts if c["elem_p"] in ("N", "O") and c["elem_l"] in ("N", "O") and c["dist"] <= 3.3]
    print("polar N/O contacts <=3.3", len(hb))
    for c in hb:
        print("  HB", c)

    # channel axis: two ligand centroids
    cents = {}
    for lig in ligs:
        cents.setdefault(lig["sub"], []).append(lig["xyz"])
    cent = {k: np.mean(v, axis=0) for k, v in cents.items()}
    print("ligand centroids", {k: np.round(v, 2).tolist() for k, v in cent.items()})
    keys = list(cent)
    if len(keys) == 2:
        sep = float(np.linalg.norm(cent[keys[0]] - cent[keys[1]]))
        print("ligand centroid separation A", round(sep, 3))
        results["ligand_separation_A"] = sep

    # interface SASA: dimer interface vs tetramer interface
    # Subunits: A1,B1 (asymmetric dimer) and A2,B2 (symmetry)
    # Canonical TTR: AB is the extensive dimer interface; A-A' / B-B' weaker?
    # Compute pairwise buried surface for all subunit pairs.
    # Use protein atoms only.
    prot_atoms = [a for a in atoms if not a["het"]]
    print("computing SASA protein assembly", len(prot_atoms))
    areas_all = sasa_points(prot_atoms, probe=1.4, n_sphere=60)
    # per subunit alone
    by_sub = defaultdict(list)
    idx_by_sub = defaultdict(list)
    for i, a in enumerate(prot_atoms):
        by_sub[a["sub"]].append(a)
        idx_by_sub[a["sub"]].append(i)
    areas_alone = {}
    for sub, ats in by_sub.items():
        ar = sasa_points(ats, probe=1.4, n_sphere=60)
        areas_alone[sub] = ar
        print(" alone", sub, "SASA", round(float(ar.sum()), 1), "n", len(ats))
    print("complex SASA", round(float(areas_all.sum()), 1))
    # pairwise BSA using complex vs monomers is not pairwise.
    # Compute BSA for each pair by SASA(i)+SASA(j)-SASA(ij)
    pair_bsa = {}
    subs_l = sorted(by_sub)
    for i in range(len(subs_l)):
        for j in range(i + 1, len(subs_l)):
            si, sj = subs_l[i], subs_l[j]
            pair_atoms = by_sub[si] + by_sub[sj]
            ar = sasa_points(pair_atoms, probe=1.4, n_sphere=48)
            bsa = float(areas_alone[si].sum() + areas_alone[sj].sum() - ar.sum())
            pair_bsa[f"{si}-{sj}"] = round(bsa, 1)
            print(f" BSA {si}-{sj}: {bsa:.1f}")
    results["pair_bsa"] = pair_bsa
    results["complex_sasa"] = float(areas_all.sum())
    results["monomer_sasa"] = {k: float(v.sum()) for k, v in areas_alone.items()}

    # ligand burial: SASA of 3MI alone vs in pocket (protein+ligand)
    lig_atoms = [a for a in atoms if a["resname"] == "3MI"]
    # group by sub
    lig_by = defaultdict(list)
    for a in lig_atoms:
        lig_by[a["sub"]].append(a)
    lig_burial = {}
    for sub, lats in lig_by.items():
        alone = sasa_points(lats, probe=1.4, n_sphere=96)
        # complex with protein
        both = prot_atoms + lats
        ar = sasa_points(both, probe=1.4, n_sphere=48)
        lig_in = ar[-len(lats):]
        lig_burial[sub] = {
            "sasa_alone": round(float(alone.sum()), 1),
            "sasa_bound": round(float(lig_in.sum()), 1),
            "buried": round(float(alone.sum() - lig_in.sum()), 1),
            "fraction_buried": round(float(1 - lig_in.sum() / alone.sum()), 3),
        }
        print("ligand burial", sub, lig_burial[sub])
    results["ligand_burial"] = lig_burial

    # residue contact summary: count unique residues within 4A, which subunits
    res_rows = []
    for k, dmin in sorted(res_min.items(), key=lambda kv: kv[1]):
        res_rows.append({
            "lig_copy": k[0], "prot_sub": k[1], "resseq": k[2], "resname": k[3], "min_dist": round(dmin, 3)
        })
    # save contacts
    import csv
    with open(f"{OUT}/3tct_contacts_4A.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(contacts[0].keys()))
        w.writeheader(); w.writerows(contacts)
    with open(f"{OUT}/3tct_residue_contacts.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res_rows[0].keys()))
        w.writeheader(); w.writerows(res_rows)

    # pocket residue frequency across both copies
    from collections import Counter
    pocket = Counter()
    for r in res_rows:
        if r["min_dist"] <= 4.0:
            pocket[(r["resname"], r["resseq"])] += 1
    print("pocket residues (name, mature? resseq) appearing in N ligand copies")
    for k, v in pocket.most_common():
        print(f"  {k[0]}{k[1]} n={v}")

    # ---- sequence mapping: PDB numbering vs UniProt ----
    # 3TCT chain starts at PRO 11. UniProt mature starts residue 21 of precursor = position 1 of mature?
    # We'll align later.

    # ---- variant structures: compare V30M vs WT at position 30 ----
    # 1TTA is normal, 1ETA is V30M according to titles. Confirm residue 30.
    for pid in ["1TTA", "1ETA", "4HIS", "4TL4"]:
        pth = load_cif(pid)
        st = MMCIFParser(QUIET=True).get_structure(pid, pth)[0]
        print("\n==", pid)
        for ch in st:
            for target in (30, 122, 10, 20, 50):
                # search residue number
                hits = [r for r in ch.get_residues() if r.id[0] == " " and r.id[1] == target]
                if hits:
                    print(f"  chain {ch.id} res {target} {hits[0].resname}")
            break

    results["n_contacts_4A"] = len(contacts)
    results["n_hb_3.3"] = len(hb)
    results["hb"] = hb
    results["pocket"] = [{"resname": k[0], "resseq": k[1], "n_copies": v} for k, v in pocket.most_common()]
    json.dump(results, open(f"{OUT}/structure_summary.json", "w"), indent=2, default=str)
    print("wrote summary")

if __name__ == "__main__":
    main()
