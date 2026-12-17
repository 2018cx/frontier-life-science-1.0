from dock import *

refs["7KK5"] = "3JD"
import pandas as pd
from scipy.spatial.distance import cdist
from Bio.SVDSuperimposer import SVDSuperimposer
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.warning")
seq = "".join(Path("P09874.fasta").read_text().splitlines()[1:])
from Bio.SeqUtils import seq1


def atoms(p):
    return {(int(l[22:26]), l[12:16].strip()): xyz(l) for l in lines(p)}


def measure(pdb, ref):
    rec = atoms(pdb)
    r2 = atoms("6BHV")
    is2 = pdb == "5DSY"
    g, s, y = (416, 457, 473) if is2 else (863, 904, 920)
    native = np.array([xyz(l) for l in lines(pdb, ref)])
    pocket = np.array(list(rec.values()))
    if not is2:
        mismatches = [
            (int(l[22:26]), l[17:20])
            for l in lines(pdb)
            if l[12:16].strip() == "CA" and seq1(l[17:20]) != seq[int(l[22:26]) - 1]
        ]
        print("seq vs P09874", pdb, len([k for k in rec if k[1] == "CA"]), mismatches)
        anchors = [
            k
            for k in rec
            if k in r2
            and 788 <= k[0] <= 1012
            and k[1] == "CA"
            and np.linalg.norm(rec[k] - rec[(g, "CA")]) <= 13
        ]
        sv = SVDSuperimposer()
        sv.set(np.array([rec[k] for k in anchors]), np.array([r2[k] for k in anchors]))
        sv.run()
        rot, tran = sv.get_rotran()
        dq = {l[12:16].strip(): xyz(l) @ rot + tran for l in lines("6BHV", "DQV")}
        print("DQV alignment", pdb, len(anchors), round(sv.get_rms(), 3))
    else:
        print(
            "5DSY distances to omitted residue 568 from UHB",
            float(
                cdist(
                    np.array([v for k, v in rec.items() if k[0] == 568]), native
                ).min()
            ),
        )
    for lig in ([ref] if not is2 else []) + [
        "CVLplus",
        "CVLneutral",
        "ketone",
        "isomer",
    ]:
        m = Chem.MolFromMolFile(lig + "_start.sdf")
        n = m.GetNumAtoms()
        if lig == ref:
            c = Chem.MolFromPDBBlock("".join(lines(pdb, ref)), sanitize=False)
            c = AllChem.AssignBondOrdersFromTemplate(m, c)
            matches = c.GetSubstructMatches(m, uniquify=False)
            assert matches
        for seed in [119, 227, 457]:
            fname = f"{pdb}_{lig}_{seed}.pdbqt"
            if not Path(fname).exists():
                continue
            for rank, block in enumerate(
                Path(fname).read_text().split("ENDMDL")[:-1], 1
            ):
                ls = block.splitlines()
                at = {int(l[6:11]): xyz(l) for l in ls if l.startswith("ATOM")}
                mp = [
                    int(k)
                    for l in ls
                    if l.startswith("REMARK INDEX MAP")
                    for k in l.split()[3:]
                ]
                mp = dict(zip(mp[::2], mp[1::2]))
                co = np.array([at[mp[i + 1]] for i in range(n)])
                score = float(next(l for l in ls if "VINA RESULT:" in l).split()[3])
                v = dict(
                    pdb=pdb,
                    lig=lig,
                    seed=seed,
                    rank=rank,
                    score=score,
                    min_dist=cdist(co, pocket).min(),
                )
                if lig == ref:
                    v["rms"] = min(
                        np.sqrt(
                            np.mean(np.sum((native[list(match)] - co) ** 2, axis=1))
                        )
                        for match in matches
                    )
                else:
                    inds = m.GetSubstructMatch(
                        Chem.MolFromSmarts("[c]-[C](=[O])-[N,C]")
                    )
                    assert inds
                    ip, ic, io, inn = inds
                    o = co[io]
                    nn = co[inn]
                    dist = lambda a, b: np.linalg.norm(a - b)
                    v["O_GlyN"] = dist(o, rec[g, "N"])
                    v["N_GlyO"] = dist(nn, rec[g, "O"]) if lig != "ketone" else np.nan
                    v["O_SerOG"] = dist(o, rec[s, "OG"])
                    v["anchor"] = int(
                        max(v["O_GlyN"], v["O_SerOG"], v["N_GlyO"]) <= 3.5
                        and lig != "ketone"
                    )
                    if not is2:
                        v["DQV_amide_rms"] = (
                            np.sqrt(
                                np.mean(
                                    [
                                        dist(co[i], dq[a]) ** 2
                                        for i, a in [(ic, "C"), (io, "O"), (inn, "N")]
                                    ]
                                )
                            )
                            if lig != "ketone"
                            else np.nan
                        )
                        v["overlap"] = int(
                            (
                                cdist(co, np.array(list(dq.values()))).min(axis=1) < 2
                            ).sum()
                        )
                        v["Tyr907_nearest"] = min(
                            dist(c, rec[k])
                            for k in rec
                            if k[0] == 907
                            and k[1] in ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"]
                            for c in co
                        )
                yield v


x = pd.DataFrame([v for p, l in refs.items() for v in measure(p, l)])
x.to_csv("../results/poses.tsv", sep="\t", index=False)
t = x[x["rank"] == 1]
print(
    "redock",
    t[t.rms.notna()][["pdb", "lig", "seed", "score", "rms"]]
    .round(3)
    .to_string(index=False),
)
print("CVL+", t[t.lig == "CVLplus"].round(3).to_string(index=False))
print(
    t.groupby(["pdb", "lig"])
    .agg(
        N=("seed", "size"),
        score=("score", "median"),
        anchor=("anchor", "sum"),
        rms=("rms", "median"),
        DQV=("DQV_amide_rms", "median"),
    )
    .round(3)
)
for name, m in t[t.pdb != "5DSY"].groupby("lig"):
    if name in refs.values():
        continue
    print(
        name,
        "n",
        len(m),
        "anchors",
        m.anchor.sum(),
        "median[min,max]",
        m[
            [
                "score",
                "O_GlyN",
                "N_GlyO",
                "O_SerOG",
                "DQV_amide_rms",
                "min_dist",
                "overlap",
                "Tyr907_nearest",
            ]
        ]
        .agg(["median", "min", "max"])
        .round(3)
        .to_string(),
    )
print(
    "all ranked redocking best RMS",
    x.loc[x.rms.notna()].groupby(["pdb", "seed"]).rms.min().round(3),
)
