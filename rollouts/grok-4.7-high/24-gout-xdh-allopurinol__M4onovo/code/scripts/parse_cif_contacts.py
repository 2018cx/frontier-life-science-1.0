#!/usr/bin/env python3
"""Parse mmCIF atom_site and compute ligand-protein contacts without external structure libs."""
import math
import shlex
from collections import defaultdict
from pathlib import Path

def parse_atom_site(path):
    lines = Path(path).read_text(errors="replace").splitlines()
    i = 0
    n = len(lines)
    atoms = []
    while i < n:
        if lines[i].strip() != "loop_":
            i += 1
            continue
        i += 1
        tags = []
        while i < n and lines[i].startswith("_"):
            tags.append(lines[i].strip().split()[0])
            i += 1
        if not tags or tags[0] != "_atom_site.group_PDB":
            # skip this loop's rows
            while i < n and lines[i].strip() not in {"#", "loop_"} and not lines[i].startswith("data_") and not lines[i].startswith("_"):
                i += 1
            continue
        idx = {t: k for k, t in enumerate(tags)}
        needed = [
            "_atom_site.group_PDB",
            "_atom_site.type_symbol",
            "_atom_site.label_atom_id",
            "_atom_site.label_alt_id",
            "_atom_site.label_comp_id",
            "_atom_site.label_asym_id",
            "_atom_site.label_seq_id",
            "_atom_site.auth_seq_id",
            "_atom_site.Cartn_x",
            "_atom_site.Cartn_y",
            "_atom_site.Cartn_z",
            "_atom_site.occupancy",
            "_atom_site.label_entity_id",
            "_atom_site.pdbx_PDB_model_num",
        ]
        while i < n and lines[i].strip() not in {"#"} and not lines[i].startswith("loop_") and not lines[i].startswith("_") and not lines[i].startswith("data_"):
            raw = lines[i]
            if not raw.strip():
                i += 1
                continue
            try:
                toks = shlex.split(raw)
            except ValueError:
                toks = raw.split()
            if len(toks) < len(tags):
                i += 1
                continue
            def g(tag, default="."):
                j = idx.get(tag)
                return toks[j] if j is not None else default
            rec = {
                "group": g("_atom_site.group_PDB"),
                "el": g("_atom_site.type_symbol"),
                "atom": g("_atom_site.label_atom_id"),
                "alt": g("_atom_site.label_alt_id"),
                "comp": g("_atom_site.label_comp_id"),
                "asym": g("_atom_site.label_asym_id"),
                "seq": g("_atom_site.label_seq_id"),
                "auth": g("_atom_site.auth_seq_id"),
                "x": float(g("_atom_site.Cartn_x")),
                "y": float(g("_atom_site.Cartn_y")),
                "z": float(g("_atom_site.Cartn_z")),
                "occ": float(g("_atom_site.occupancy", "1")) if g("_atom_site.occupancy") not in {".", "?"} else 1.0,
                "entity": g("_atom_site.label_entity_id"),
                "model": g("_atom_site.pdbx_PDB_model_num"),
            }
            atoms.append(rec)
            i += 1
        break
    return atoms

def dist(a, b):
    return math.sqrt((a["x"]-b["x"])**2 + (a["y"]-b["y"])**2 + (a["z"]-b["z"])**2)

def summarize(path, ligand_comps, model="1"):
    atoms = parse_atom_site(path)
    atoms = [a for a in atoms if a["model"] in {model, ".", "?"} and a["alt"] in {".", "?", "A"}]
    print(f"\nFILE {path} atoms {len(atoms)}")
    comps = defaultdict(int)
    for a in atoms:
        if a["group"] != "ATOM":
            comps[a["comp"]] += 1
    print("HETERO atom counts:", dict(comps))
    lig = [a for a in atoms if a["comp"] in ligand_comps and a["el"] != "H"]
    print(f"ligand atoms {len(lig)} comps {sorted(set(a['comp'] for a in lig))}")
    # group ligands by asym+auth
    groups = defaultdict(list)
    for a in lig:
        groups[(a["comp"], a["asym"], a["auth"])].append(a)
    prot = [a for a in atoms if a["group"] == "ATOM" and a["el"] != "H"]
    # metals / cofactors of interest
    cof = [a for a in atoms if a["comp"] in {"ZXF","EAK","DYI","MTE","MOS","FAD","FES","CA","SAL"} and a["el"] != "H"]
    for key, latoms in groups.items():
        print(f"\nLIGAND {key} natoms {len(latoms)}")
        # nearest protein residues
        best = {}  # (asym, auth, comp) -> min dist, atom pair
        for la in latoms:
            for pa in prot:
                d = dist(la, pa)
                if d > 5.0:
                    continue
                rk = (pa["asym"], pa["auth"], pa["comp"], pa["seq"])
                prev = best.get(rk)
                if prev is None or d < prev[0]:
                    best[rk] = (d, la["atom"], pa["atom"], pa["el"])
        rows = sorted(best.items(), key=lambda kv: kv[1][0])
        print(f"residues within 5.0 A: {len(rows)}")
        for rk, (d, la, pa, el) in rows[:25]:
            print(f"  {d:5.2f}  chain {rk[0]} auth {rk[1]:>5} seq {rk[3]:>5} {rk[2]}  lig {la} -- {pa}")
        # min distance to Mo or S of molybdopterin cofactors in same neighborhood
        mo_atoms = [a for a in atoms if a["el"] == "Mo" or (a["comp"] in {"ZXF","EAK","DYI","MTE","MOS"} and a["atom"] in {"MO","S","SD","O1","O2","OM1","OM2","S1","SX"})]
        # compute min to any Mo
        mos = [a for a in atoms if a["el"] == "Mo"]
        if mos and latoms:
            mind = min(dist(la, m) for la in latoms for m in mos)
            # which mo
            pair = min(((dist(la, m), la, m) for la in latoms for m in mos), key=lambda t: t[0])
            print(f"  min ligand-Mo distance {pair[0]:.3f} A  ligatom {pair[1]['atom']} Mo asym {pair[2]['asym']} comp {pair[2]['comp']} auth {pair[2]['auth']}")
            # atoms within 2.6 of Mo (coordination sphere)
            close = []
            for a in atoms:
                if a["el"] == "H":
                    continue
                d = dist(a, pair[2])
                if d < 2.8 and not (a["el"]=="Mo" and a["asym"]==pair[2]["asym"] and a["atom"]==pair[2]["atom"]):
                    close.append((d, a["comp"], a["atom"], a["asym"], a["auth"], a["el"]))
            close.sort()
            print("  atoms within 2.8 A of that Mo:")
            for c in close:
                print(f"    {c[0]:5.3f} {c[5]:2} {c[1]} {c[2]} chain {c[3]} auth {c[4]}")

if __name__ == "__main__":
    import sys
    summarize(sys.argv[1], set(sys.argv[2].split(",")))
