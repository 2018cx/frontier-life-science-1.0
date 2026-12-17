from fetch import raw
from pathlib import Path
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices
import gemmi, numpy as np, pandas as pd, re
from scipy.spatial.distance import cdist
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors as dm

out = Path("/app/analysis/tables")
s2, s1 = [str(SeqIO.read(raw / (p + ".fa"), "fasta").seq) for p in ("P31639", "P13866")]
al = Align.PairwiseAligner(
    mode="global",
    substitution_matrix=substitution_matrices.load("BLOSUM62"),
    open_gap_score=-10,
    extend_gap_score=-0.5,
)
ali = al.align(s2, s1)[0]
mp = {i + 1: j + 1 for i, j in ali.indices.T if min(i, j) >= 0}
tm = [
    (int(a), int(b), n)
    for a, b, n in re.findall(
        'TRANSMEM (\\d+)..(\\d+); /note="Helical; Name=(TM\\d+)"',
        (raw / "u2.topo").read_text(),
    )
]


def pos(a):
    return np.array(list(a.pos))


def get(i):
    return gemmi.read_structure(str(raw / (i + ".cif")))[0]


def atoms(m):
    return [
        (r, a)
        for c in m
        if c.name in ("A", "B")
        for r in c
        if r.het_flag == "A"
        for a in r
        if not a.is_hydrogen()
    ]


def lig(m, id):
    return next(r for c in m for r in c if r.name == id)


def ca(m):
    return {
        r.seqid.num: pos(r["CA"][0]) for r in m["A"] if r.het_flag == "A" and "CA" in r
    }


def xyz(r):
    return np.array([pos(a) for a in r])


def fit(x, y):
    X = x - x.mean(0)
    Y = y - y.mean(0)
    u, s, v = np.linalg.svd(X.T @ Y)
    u[:, -1] *= np.linalg.det(u @ v)
    R = u @ v
    transform = lambda z: (z - x.mean(0)) @ R + y.mean(0)
    return transform, np.mean(np.sum((transform(x) - y) ** 2, 1)) ** 0.5


m = get("8hez")
l = lig(m, "LE6")
L = xyz(l)
sugar = np.array(
    [
        a.name
        in ["C" + str(i) for i in range(16, 22)] + ["O" + str(i) for i in range(2, 7)]
        for a in l
    ]
)
aryl = np.array([a.name in ["C" + str(i) for i in range(1, 7)] + ["CL1"] for a in l])
parts = np.select([sugar, aryl], ["sugar", "chloroaryl"], default="benzyl/ethoxy")
C = ca(m)
S = L[sugar].mean(0)


def match(i, ids=None):
    mm = get(i)
    B = ca(mm)
    mapping = mp if i in ["7wmv", "7yni", "7sl8", "7sla"] else {j: j for j in C}
    ids = [j for j in (C if ids is None else ids) if j in C and mapping.get(j) in B]
    tr, rms = fit(np.array([B[mapping[j]] for j in ids]), np.array([C[j] for j in ids]))
    return mm, tr, rms, len(ids)


def checklig(id, i):
    # Reconstruct from CCD bond orders, 3D stereochemistry from model coordinates only
    lig1 = lig(get(i), id)
    d = gemmi.cif.read(str(raw / (id + ".cif"))).sole_block()
    b = Chem.RWMol()
    ix = {a.name: b.AddAtom(Chem.Atom(a.element.name)) for a in lig1}
    cf = Chem.Conformer(len(ix))
    for a in lig1:
        cf.SetAtomPosition(ix[a.name], list(a.pos))
    cf.Set3D(True)
    b.AddConformer(cf)
    for a1, a2, t in d.find(
        "_chem_comp_bond.", ["atom_id_1", "atom_id_2", "value_order"]
    ):
        if a1 in ix and a2 in ix:
            b.AddBond(
                ix[a1],
                ix[a2],
                {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE}[t],
            )
    z = b.GetMol()
    Chem.SanitizeMol(z)
    Chem.AssignStereochemistryFrom3D(z)
    return z


if __name__ == "__main__":
    print(
        "global alignment",
        len(s2),
        len(s1),
        len(mp),
        sum(s2[i - 1] == s1[j - 1] for i, j in mp.items()),
    )
    (out / "alignment.txt").write_text(str(ali))
    print("chain A aligned residues")
    for i, u in [
        ("8hez", s2),
        ("7wmv", s1),
        ("7ynj", s2),
        ("7ynk", s2),
        ("7vsi", s2),
        ("9kkq", s2),
        ("9kmn", s2),
    ]:
        model = get(i)
        print(
            i,
            len(ca(model)),
            sum(
                gemmi.find_tabulated_residue(r.name).one_letter_code
                != u[r.seqid.num - 1]
                for r in model["A"]
                if r.het_flag == "A"
            ),
        )
    for id, mol in [
        (
            "PubChem name dapagliflozin",
            Chem.SDMolSupplier(str(raw / "dapaName.sdf"))[0],
        ),
        ("PubChem 9887712", Chem.SDMolSupplier(str(raw / "dapa.sdf"))[0]),
        ("8HEZ A LE6 802", checklig("LE6", "8hez")),
        ("8HG7 LFL", checklig("LFL", "8hg7")),
    ]:
        print(
            id, dm.CalcMolFormula(mol), Chem.MolToInchiKey(mol), Chem.MolToSmiles(mol)
        )
    print(
        "ligand occupancy/B range",
        len(l),
        min(a.occ for a in l),
        max(a.occ for a in l),
        min(a.b_iso for a in l),
        max(a.b_iso for a in l),
    )
    print("protein B median", np.median([a.b_iso for r, a in atoms(m)]))
    print(
        "chain B minimum", cdist(L, np.array([pos(a) for r in m["B"] for a in r])).min()
    )
    rows = []
    for r, a in atoms(m):
        n = r.seqid.num
        for j, b in enumerate(l):
            dist = a.pos.dist(b.pos)
            if dist > 6:
                continue
            rows.append(
                [
                    n,
                    s2[n - 1] + str(n),
                    s1[mp[n] - 1] + str(mp[n]),
                    next((h for f, t, h in tm if f <= n <= t), "loop"),
                    a.name,
                    b.name,
                    parts[j],
                    dist,
                    dist <= 3.5
                    and a.element.name in ("N", "O")
                    and b.element.name == "O",
                ]
            )
    df = pd.DataFrame(
        rows,
        columns=[
            "n",
            "SGLT2",
            "SGLT1",
            "helix",
            "protein",
            "LE6",
            "part",
            "d",
            "polar",
        ],
    )
    df.to_csv(out / "contacts.tsv", sep="\t", index=False)
    dd = df.sort_values("d").drop_duplicates("n").sort_values("n")
    print(dd[dd.d <= 5].round(3).to_string(index=False))
    print("polar candidates", df[df.polar].round(3).to_string(index=False))
    for c in [3.5, 4, 4.5, 5, 6]:
        sub = dd[dd.d <= c]
        print(
            "cutoff",
            c,
            len(sub),
            "conserved",
            sum(t[0] == u[0] for t, u in zip(sub.SGLT2, sub.SGLT1)),
            {
                p: ", ".join(sorted(x.SGLT2.unique()))
                for p, x in df[df.d <= c].groupby("part")
            },
        )
    for r in [r for c in m for r in c if r.name in ["NA", "HOH"]]:
        print(
            r.name,
            r.seqid.num,
            "nearest ligand",
            min((round(r[0].pos.dist(a.pos), 3), a.name) for a in l),
            "neighbors",
            [
                (q.name, q.seqid.num, a.name, round(a.pos.dist(r[0].pos), 2))
                for q, a in atoms(m)
                if a.pos.dist(r[0].pos) < (3 if r.name == "NA" else 3.5)
                and a.element.name in ("N", "O")
            ],
        )
