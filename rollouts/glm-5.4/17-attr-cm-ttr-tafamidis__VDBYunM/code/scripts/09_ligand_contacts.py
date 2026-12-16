"""Ligand binding geometry in TTR tetramers.
For every copy of a ligand in a PDB entry: protein residues within 4 A per
chain, polar contacts (ligand N/O to protein N/O < 3.5 A), ligand surface
buried on binding (Shrake-Rupley SASA of the ligand alone vs in the complex),
and whether the contacted chains come from the two different dimers.
Usage: python 09_ligand_contacts.py 1ICT:T44 3TCT:<ligand id>
"""
import copy
import itertools
import sys

import numpy as np
import pandas as pd
from Bio.PDB import ShrakeRupley
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Structure import Structure

src = open("/app/analysis/scripts/04_structure.py").read()
exec(src[:src.index("# ---------------- (a) entry annotation")])


def chain_atoms(ch):
    return [(a, r) for r in ch if r.id[0] == " " for a in r]


def run(pid, ligname, out_rows, outfile):
    m = load(pid)[0]
    ligs = [r for r in m.get_residues() if r.resname == ligname]
    ttr = [c for c in m if is_ttr(c)]
    if not ligs:
        print(pid, "no ligand", ligname); return
    # the 4 TTR chains closest to the first ligand copy = one tetramer
    L0 = np.array([a.coord for a in ligs[0]])
    chs = sorted(ttr, key=lambda c: np.min(np.linalg.norm(
        np.array([a.coord for a, _ in chain_atoms(c)])[:, None, :] - L0[None, :, :], axis=2)))[:4]
    xyz = {c.id: np.array([a.coord for a, _ in chain_atoms(c)]) for c in chs}
    C = pd.DataFrame(0, index=list(xyz), columns=list(xyz))
    for a, b in itertools.permutations(xyz, 2):
        C.loc[a, b] = int((np.linalg.norm(xyz[a][:, None, :] - xyz[b][None, :, :], axis=2) < 4.0).sum())
    partner = {a: C.loc[a].idxmax() for a in C.index}
    print(f"\n{pid} ligand {ligname}: {len(ligs)} copies; chains {list(xyz)}; dimer partners {partner}")
    print("chain contact matrix (atom pairs < 4 A):\n" + C.to_string())
    sr = ShrakeRupley(probe_radius=1.4, n_points=240)
    for L in ligs:
        Lx = np.array([a.coord for a in L])
        Lpol = np.array([la.element for la in L]) != "C"
        per_chain, polar = {}, {}
        for ch in chs:
            atoms = chain_atoms(ch)
            X = np.array([a.coord for a, _ in atoms])
            d = np.linalg.norm(Lx[:, None, :] - X[None, :, :], axis=2)
            near = [i for i, col in enumerate((d < 4.0).T) if col.any()]
            if not near:
                continue
            per_chain[ch.id] = sorted({atoms[i][1].id[1] for i in near})
            pol = []
            for i in near:
                a, r = atoms[i]
                if a.element in ("N", "O", "S") and d[Lpol, i].min() < 3.5:
                    pol.append(f"{AA1[r.resname]}{r.id[1]}-{a.get_id()}")
            polar[ch.id] = sorted(set(pol))
        # ligand SASA free and bound (complex = 4 protein chains + this ligand)
        cx = Structure("c"); cm = Model(0)
        for ch in chs:
            cp = copy.deepcopy(ch)
            for res in list(cp):
                if res.id[0] != " ":
                    cp.detach_child(res.id)
            cm.add(cp)
        lig_copy = copy.deepcopy(L)
        lc = Chain("L"); lc.add(lig_copy); cm.add(lc)
        sr.compute(cm, level="A")
        s_bound = sum(a.sasa for a in lig_copy.get_atoms())
        ls = Structure("l"); lm = Model(0); lf = Chain("L"); lf.add(copy.deepcopy(L)); lm.add(lf); ls.add(lm)
        sr.compute(ls, level="A")
        s_free = sum(a.sasa for a in ls.get_atoms())
        chains = list(per_chain)
        cross = (partner[chains[0]] != chains[1]) if len(chains) >= 2 else None
        row = {"pdb": pid, "ligand": ligname, "copy": f"{L.get_parent().id}:{L.id[1]}",
               "chains_within_4A": ";".join(f"{c}({len(v)})" for c, v in per_chain.items()),
               "residues": ";".join(f"{c}:{','.join(map(str, v))}" for c, v in per_chain.items()),
               "polar_contacts": ";".join(f"{c}:{','.join(v)}" for c, v in polar.items()),
               "ligand_sasa_free": round(s_free, 1), "ligand_sasa_bound": round(s_bound, 1),
               "ligand_buried_fraction": round(1 - s_bound / s_free, 3),
               "contacts_two_different_dimers": cross}
        print(row["copy"], "| chains:", row["chains_within_4A"], "| polar:", row["polar_contacts"],
              f"| SASA free {s_free:.0f} bound {s_bound:.0f} buried {row['ligand_buried_fraction']:.2f} | across dimers: {cross}")
        for c, v in per_chain.items():
            print(f"    chain {c}: {v}")
        out_rows.append(row)
    pd.DataFrame(out_rows).to_csv(outfile, index=False)


if __name__ == "__main__":
    rows = []
    for arg in sys.argv[1:]:
        pid, lg = arg.split(":")
        run(pid, lg, rows, "/app/analysis/tables/ligand_contacts.csv")
