from pathlib import Path
from Bio.PDB import PDBParser, ShrakeRupley
from Bio.PDB.Polypeptide import protein_letters_3to1 as AA
from Bio.Align import PairwiseAligner, substitution_matrices
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from Bio.SVDSuperimposer import SVDSuperimposer
import numpy as np, json, gzip, xml.etree.ElementTree as ET, copy, itertools, re
from functools import lru_cache

root = Path(__file__).resolve().parent
raw = root / "raw"
out = root / "results"


@lru_cache(None)
def model(p):
    m = PDBParser(QUIET=True).get_structure(p, str(raw / (p + ".pdb")))[0]
    for ch in m:
        for r in list(ch):
            if r.id[0] != " " or r.resname not in AA:
                ch.detach_child(r.id)
                continue
            for a in list(r):
                if a.element in ["H", "D"] or a.occupancy == 0:
                    r.detach_child(a.id)
    return m


def seq(c):
    return "".join(AA[r.resname] for r in c)


def seqres(p, c):
    return "".join(
        AA[q]
        for l in (raw / (p + ".pdb")).read_text().splitlines()
        if l.startswith("SEQRES") and l[11] == c
        for q in l[19:].split()
    )


def name(r):
    return AA.get(r.resname, r.resname) + str(r.id[1]) + r.id[2].strip()


def atomid(a):
    return a.parent.parent.id + "." + name(a.parent) + "." + a.id


def arr(atoms):
    return np.array([a.coord for a in atoms], float)


def atoms(m, chs):
    return [a for c in chs for a in m[c].get_atoms()]


def contacts(aa, bb, cut=5):
    x = cKDTree(arr(aa)).sparse_distance_matrix(
        cKDTree(arr(bb)), cut, output_type="dict"
    )
    return sorted(
        [(aa[i], bb[j], d) for (i, j), d in x.items()], key=lambda row: row[2]
    )


proteins = {
    p.name.split("_")[1]: json.loads(p.read_text()) for p in raw.glob("uniprot*.json")
}
s = {g: j["sequence"]["value"] for g, j in proteins.items()}
aligner = PairwiseAligner(
    mode="global",
    substitution_matrix=substitution_matrices.load("BLOSUM62"),
    open_gap_score=-10,
    extend_gap_score=-0.5,
)


def match(a, b):
    return {
        int(i): int(j)
        for i, j in zip(*aligner.align(a, b)[0].indices)
        if i >= 0 and j >= 0
    }


def fit(x, y):
    sup = SVDSuperimposer()
    sup.set(np.array(x), np.array(y))
    sup.run()
    rot, trans = sup.get_rotran()
    return rot, trans, sup.get_rms()


def superpose(ref, mob, thresh=2.0):
    cr = list(ref)
    cm = list(mob)
    pairs = [
        (cr[i], cm[j])
        for i, j in match(seq(ref), seq(mob)).items()
        if "CA" in cr[i] and "CA" in cm[j]
    ]
    x, y = [arr([p[k]["CA"] for p in pairs]) for k in [0, 1]]
    keep = np.arange(len(x))
    for _ in range(8):
        r, t, rms = fit(x[keep], y[keep])
        d = np.linalg.norm(y @ r + t - x, axis=1)
        sub = keep[d[keep] < thresh]
        if len(sub) == len(keep):
            break
        keep = sub
    return r, t, rms, len(keep), dict(pairs)


def sasa(m, chs, points=600):
    x = copy.deepcopy(m)
    for c in list(x):
        if c.id not in chs:
            x.detach_child(c.id)
    ShrakeRupley(n_points=points, probe_radius=1.4).compute(x, level="R")
    return {(c.id, r.id[1]): r.sasa for c in x for r in c}


def template(pdb="4OGY", chs="AHL", cut=4.0):
    m = model(pdb)
    a, b = atoms(m, chs[0]), atoms(m, chs[1:])
    ct = contacts(a, b, cut)
    epi = {x.parent.id[1] for x, y, d in ct}
    return m, a, b, ct, epi
