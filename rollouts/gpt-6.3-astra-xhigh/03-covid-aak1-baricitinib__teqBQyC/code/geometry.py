from dock import *
from Bio import Align, SeqIO
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
from rdkit.Chem import rdMolAlign
import pandas as pd, json

parser = PDBParser(QUIET=True)
seq = lambda k: str(SeqIO.read("raw/" + k + ".fa", "fasta").seq)
a, b = seq("AAK1"), seq("BMP2K")
al = Align.PairwiseAligner(
    mode="local",
    match_score=2,
    mismatch_score=-1,
    open_gap_score=-8,
    extend_gap_score=-0.5,
)
alignment = al.align(b[37:345], a[:365])[0]
mapping = {int(i + 38): int(j + 1) for i, j in alignment.indices.T if min(i, j) >= 0}
print(
    "paired residues, identical",
    len(mapping),
    sum(b[i - 1] == a[j - 1] for i, j in mapping.items()),
)


def chain(p):
    return parser.get_structure(p, "raw/" + p + ".pdb")[0]["A"]


def aa(c):
    return [r for r in c if r.id[0] == " "]


def hv(r):
    return [i for i in r if i.element != "H"]


def xyz(r):
    return np.array([i.coord for i in hv(r)])


def lig(c, l):
    return next(r for r in c if r.resname == l)


def template(ligand):
    return Chem.MolFromMolFile("raw/" + ligand + ".sdf")


def actual(p, code, ligand):
    block = (
        "\n".join(
            s
            for s in Path("raw/" + p + ".pdb").read_text().splitlines()
            if s.startswith("HETATM")
            and s[21] == "A"
            and s[17:20] == code
            and s[16] in " A"
            and s[76:78].strip() != "H"
        )
        + "\nEND\n"
    )
    obs = Chem.MolFromPDBBlock(block, sanitize=False, removeHs=False)
    t = template(ligand)
    mol = AllChem.AssignBondOrdersFromTemplate(t, obs)
    match = mol.GetSubstructMatch(t)
    assert len(match) == mol.GetNumAtoms() == t.GetNumAtoms()
    return mol.GetConformer().GetPositions()[list(match)]


def rms(ref, test, l):
    t = template(l)
    matches = t.GetSubstructMatches(t, uniquify=False)
    return min(
        np.sqrt(np.mean(np.sum((ref - test[list(m)]) ** 2, axis=1))) for m in matches
    )


def coords(p, l, seed):
    path = Path(f"dock/{p}_{l}_{seed}.pdbqt")
    s = path.read_text().split("ENDMDL")[0].splitlines()
    ind = [
        int(j)
        for line in s
        if line.startswith("REMARK INDEX MAP")
        for j in line.split()[3:]
    ]
    idx = dict(zip(ind[0::2], ind[1::2]))
    cs = {
        int(t[6:11]): [float(t[x : x + 8]) for x in [30, 38, 46]]
        for t in s
        if t.startswith("ATOM")
    }
    score = float(next(t for t in s if "VINA RESULT:" in t).split()[3])
    return np.array([cs[idx[j + 1]] for j in range(template(l).GetNumAtoms())]), score


def near(c, L, cut):
    return [r.id[1] for r in aa(c) if cdist(xyz(r), L).min() <= cut]


def xform(X, Y):
    u, d, v = np.linalg.svd((X - X.mean(0)).T @ (Y - Y.mean(0)))
    u[:, -1] *= np.sign(np.linalg.det(u @ v))
    return lambda L: (L - X.mean(0)) @ (u @ v) + Y.mean(0)


def hd(c, L):
    t = template("baricitinib")
    acc = [
        i.GetIdx()
        for i in t.GetAtoms()
        if i.GetSymbol() == "N"
        and i.GetIsAromatic()
        and i.GetTotalNumHs() == 0
        and i.GetDegree() == 2
    ]
    don = [
        i.GetIdx()
        for i in t.GetAtoms()
        if i.GetSymbol() == "N" and i.GetTotalNumHs() == 1
    ]
    assert len(don) == 1
    return [
        min(np.linalg.norm(L[i] - c[129]["N"].coord) for i in acc),
        np.linalg.norm(L[don[0]] - c[127]["O"].coord),
        np.linalg.norm(L[don[0]] - c[129]["O"].coord),
    ]


B = chain("4W9X")
L = actual("4W9X", "3JW", "baricitinib")
pocket = near(B, L, 4)
local = near(B, L, 7)
print(
    "4W9X",
    len(L),
    "atoms; ligand occupancy range",
    np.ptp([at.occupancy for at in hv(lig(B, "3JW"))]),
    "min",
    min(at.occupancy for at in hv(lig(B, "3JW"))),
)
print(
    "contacts <=4A",
    len(pocket),
    "identical",
    sum(a[mapping[i] - 1] == b[i - 1] for i in pocket),
    " ".join(f"{b[i-1]}{i}:{a[mapping[i]-1]}{mapping[i]}" for i in pocket),
)
rows = []
docks = []
refs = json.loads(Path("raw/pdb.json").read_text())["Q2M2I8"]
print(
    "AAK1 kinase-sized PDB entries",
    sorted({r["pdb_id"] for r in refs if r["coverage"] > 0.3}),
)
print("baricitinib key", Chem.MolToInchiKey(template("baricitinib")))
for p, l in ALL.items():
    c = chain(p)
    keep = [
        i
        for i in local
        if mapping.get(i, 0) in c and "CA" in B[i] and "CA" in c[mapping[i]]
    ]
    X = np.array([B[i]["CA"].coord for i in keep])
    Y = np.array([c[mapping[i]]["CA"].coord for i in keep])
    tr = xform(X, Y)
    T = tr(L)
    rmsd = np.sqrt(np.mean(np.sum((tr(X) - Y) ** 2, axis=1)))
    allcoords = np.vstack([xyz(r) for r in aa(c)])
    D = cdist(allcoords, T)
    cl = (D < 2).sum()
    nint = len(set(near(c, T, 4)) & set(near(c, xyz(lig(c, l)), 4)))
    nmatch = sum(seq1(r.resname) == a[r.id[1] - 1] for r in aa(c))
    missing = [i for i in pocket if mapping[i] not in c]
    rows.append(
        [
            p,
            l,
            Chem.MolToInchiKey(template(l)),
            len(aa(c)),
            nmatch,
            len(keep),
            rmsd,
            len(missing),
            D.min(),
            cl,
            nint,
            *hd(c, T),
        ]
    )
    if p not in ("4WSQ", "5L4Q", "5TE0"):
        continue
    # Check if omitted receptor residues approach the pocket
    represented = {
        int(s[22:26])
        for s in Path("dock/" + p + ".pdbqt").read_text().splitlines()
        if s.startswith("ATOM")
    }
    print(
        p,
        "omitted residue: nearest transferred drug atom",
        [
            (r.id[1], round(cdist(xyz(r), T).min(), 2))
            for r in aa(c)
            if r.id[1] not in represented
        ],
    )
    native = actual(p, l, l)
    for seed in [221, 547, 819]:
        if not all(
            Path(f"dock/{p}_{mol}_{seed}.pdbqt").exists() for mol in [l, "baricitinib"]
        ):
            continue
        ref, score0 = coords(p, l, seed)
        bar, score = coords(p, "baricitinib", seed)
        docks.append(
            [
                p,
                l,
                seed,
                score0,
                rms(native, ref, l),
                score,
                rms(T, bar, "baricitinib"),
                cdist(allcoords, bar).min(),
                *hd(c, bar),
            ]
        )
g = pd.DataFrame(
    rows,
    columns="pdb ligand key nAA nmatch nCA localRMS missing minD clashes shared_contacts N129 O127 O129".split(),
)
g.to_csv("tables/transfer.tsv", sep="\t", index=False)
print(g.round(3).to_string(index=False))
d = pd.DataFrame(
    docks,
    columns="pdb ligand seed ref_score native_rms bar_score transfer_rms minD N129 O127 O129".split(),
)
d.to_csv("tables/docking.tsv", sep="\t", index=False)
print(d.round(3).to_string(index=False))
print(
    "top pose <=2A native",
    sum(d.native_rms <= 2),
    "transferred",
    sum(d.transfer_rms <= 2),
    "of",
    len(d),
)
ctrl = []
for model in ["4W9X", "BMPbuilt"]:
    observed = {
        int(s[22:26])
        for s in Path("dock/" + model + ".pdbqt").read_text().splitlines()
        if s.startswith("ATOM")
    }
    print(
        model,
        "omitted <=4A",
        set(pocket) - observed,
        "nearest omitted",
        min(cdist(xyz(r), L).min() for r in aa(B) if r.id[1] not in observed),
    )
    for seed in [221, 547, 819]:
        pose, score = coords(model, "baricitinib", seed)
        ctrl.append([model, seed, score, rms(L, pose, "baricitinib")])
cdf = pd.DataFrame(ctrl, columns=["model", "seed", "score", "redock_rms"])
cdf.to_csv("tables/bar_control.tsv", sep="\t", index=False)
print(cdf.round(3).to_string(index=False))
print(
    "native min,max",
    d.native_rms.min(),
    d.native_rms.max(),
    "transfer min,max",
    d.transfer_rms.min(),
    d.transfer_rms.max(),
    "clashing templates",
    sum(g.clashes > 0),
    "hinge pairs <=3.5",
    sum((d.N129 <= 3.5) & (d.O127 <= 3.5)),
)
