from chem import *
import numpy as np, networkx as nx
from scipy.spatial.distance import cdist
from scipy.spatial import cKDTree
from scipy.stats import rankdata
from Bio import SeqIO

seq = SeqIO.read(R / "acly.fa", "fasta").seq


def model(pid):
    return gemmi.read_structure(str(R / (pid + ".cif.gz")))[0]


def coords(at):
    return np.array([a.pos.tolist() for a in at if a.element.name != "H"])


def protein(m):
    a = [
        (c.name, r.name, r.seqid.num, b)
        for c in m
        for r in c
        if r.het_flag == "A"
        for b in r
        if b.element.name != "H"
    ]
    return coords([i[-1] for i in a]), a


def contacts(m, l):
    xp, names = protein(m)
    xs = coords(l)
    dd = cdist(xp, xs)
    inter = []
    rows = []
    for i in np.where(dd.min(1) < 5)[0]:
        c, r, j, b = names[i]
        k = dd[i].argmin()
        rows.append([c, r, j, b.name, l[k].name, dd[i, k]])
    a = (
        pd.DataFrame(rows, columns="chain aa pos atom ligatom d".split())
        .sort_values("d")
        .drop_duplicates(["chain", "pos"])
    )
    return a


def graph(code, limit=None):
    b = gemmi.cif.read_file(str(R / (code + ".cif"))).sole_block()
    g = nx.Graph()
    for a, e in b.find("_chem_comp_atom.", ["atom_id", "type_symbol"]):
        if e != "H" and (limit is None or a in limit):
            g.add_node(a, elem=e)
    for a, d in b.find("_chem_comp_bond.", ["atom_id_1", "atom_id_2"]):
        if a in g and d in g:
            g.add_edge(a, d)
    return g


def fit(x, y):
    a = x.mean(0)
    b = y.mean(0)
    u, _, vt = np.linalg.svd((x - a).T @ (y - b))
    rot = u @ np.diag([1, 1, np.linalg.det(u @ vt)]) @ vt
    return lambda z: (z - a) @ rot + b


def rms(x, y):
    return np.sqrt(((x - y) ** 2).sum(1).mean())


def align(m, w, l, near):
    # C-alpha fit on matching author positions in anchor-bearing chain A only
    def ca(q):
        return {
            r.seqid.num: np.array(r["CA"][0].pos.tolist())
            for r in q["A"]
            if r.het_flag == "A" and "CA" in r
        }

    a, b = ca(m), ca(w)
    ids = [k for k in sorted(a.keys() & b.keys()) if cdist([b[k]], near).min() < 14]
    x = np.array([a[k] for k in ids])
    y = np.array([b[k] for k in ids])
    t = fit(x, y)
    return t, len(x), rms(t(x), y)


def ligand(m, c, n):
    return next(r for r in m[c] if r.seqid.num == n)


if __name__ == "__main__":
    ref = model("9r90")
    wl = ligand(ref, "A", 1202)
    wx = coords(wl)
    wg = graph("W1K", {a.name for a in wl})
    print(
        "W1K model components",
        len(wg),
        nx.number_connected_components(wg),
        "of",
        len(graph("W1K")),
    )
    sets = []
    tabs = []
    for id, num in [
        ("9r90", 1202),
        ("6uuz", 1201),
        ("6uv5", 1201),
        ("7rig", 1202),
        ("9r90", 1201),
    ]:
        m = model(id)
        l = ligand(m, "A", num)
        tab = contacts(m, l)
        tab["pdb"] = id
        tab["lig"] = l.name
        tabs.append(tab)
        q = tab[tab.d < 4]
        st = set(q.pos)
        sets.append(st)
        print(
            id,
            l.name,
            "contacts",
            len(q),
            "chain counts",
            q.groupby("chain").size().to_dict(),
            "res num",
            sorted(st),
        )
        if l.name == "W1K":
            print(q.round(3).to_string(index=False))
        if l.name in ["COA", "ACO", "Q5B"]:
            t, k, z = align(m, ref, l, wx)
            mapper = nx.algorithms.isomorphism.GraphMatcher(
                graph(l.name), wg, node_match=lambda a, b: a["elem"] == b["elem"]
            )
            maps = list(mapper.subgraph_isomorphisms_iter())
            err = [
                rms(
                    t(coords([l[a][0] for a in u])),
                    coords([wl[b][0] for b in u.values()]),
                )
                for u in maps
            ]
            print(
                "local CA n,rms; graph matches; best ligand rms under protein fit",
                k,
                round(z, 3),
                len(maps),
                round(min(err), 3),
            )
            if l.name == "COA":
                print("CoA match", maps[np.argmin(err)])
        if id == "7rig":
            ep = coords(next(r for r in m["A"] if r.seqid.num == 175))
            print(
                "E175 nearest ligand across chains:",
                {
                    n: round(
                        min(
                            cdist(ep, coords(g)).min()
                            for c in m
                            for g in c
                            if g.name == n
                        ),
                        2,
                    )
                    for n in ["Q5B", "COA", "ADP", "FLC"]
                },
            )
    print(
        "core across W1K COA ACO Q5B",
        sorted(set.intersection(*sets[:4])),
        "ADP common W1K",
        sorted(sets[0] & sets[-1]),
    )
    pd.concat(tabs).to_csv(O / "contacts.tsv", sep="\t", index=False)
