from structure import *
from rdkit.Chem import AllChem
import sys

# Capped thioesters to sample only the acyl end. Retain the crystallographic/EM anchor, not cap, in evaluating clashes.
models = []
for pid, c, num in [
    ("6uv5", "A", 1201),
    ("6ui9", "A", 1204),
    ("7lla", "A", 1201),
    ("7lj9", "D", 1201),
]:
    m = model(pid)
    l = ligand(m, c, num)
    prot, an = protein(m)
    ref = coords([l[n][0] for n in ["S1P", "C", "O", "CH3"]])
    fixed = coords([a for a in l if a.name not in ["S1P", "C", "O", "CH3"]])
    tree = cKDTree(np.vstack((prot, fixed)))
    print(
        pid,
        "native acetyl methyl min distance protein or remaining CoA",
        round(tree.query(ref[-1])[0], 3),
        "fixed C2P to carbonyl",
        round(l["C2P"][0].pos.dist(l["C"][0].pos), 2),
    )
    models.append((pid, ref, tree, prot, an))
cap = Chem.MolFromSmiles("CS")
ac = rx.RunReactants([ba, cap])[0][0]
Chem.SanitizeMol(ac)
(center,) = [
    i for i, t in Chem.FindMolChiralCenters(ac, includeUnassigned=True) if t == "?"
]
mols = {}
for i, flag in enumerate(
    [Chem.ChiralType.CHI_TETRAHEDRAL_CCW, Chem.ChiralType.CHI_TETRAHEDRAL_CW]
):
    p = Chem.Mol(ac)
    p.GetAtomWithIdx(center).SetChiralTag(flag)
    Chem.AssignStereochemistry(p, cleanIt=True, force=True)
    mols["BA_" + p.GetAtomWithIdx(center).GetProp("_CIPCode")] = p
mols.update(
    {
        n: Chem.MolFromSmiles(sm)
        for n, sm in [
            ("linear_C16", "CSC(=O)CCCCCCCCCCCCCCC"),
            ("pivaloyl", "CSC(=O)C(C)(C)C"),
            ("W1K_tail", "CSC(=O)C(C)(C)CCCCc1ccc(CCCCC(C)(C)C(=O)O)cc1"),
        ]
    }
)
rows = []
sensitive = []
with Chem.SDWriter(str(O / "aligned_probes.sdf")) as writer:
    for name, p in mols.items():
        print(name, Chem.MolToSmiles(p), flush=True)
        params = AllChem.ETKDGv3()
        params.randomSeed = 814
        params.numThreads = 3
        params.pruneRmsThresh = -1
        h = Chem.AddHs(p)
        ids = AllChem.EmbedMultipleConfs(h, 300, params)
        m = Chem.RemoveHs(h)
        anchor = m.GetSubstructMatch(Chem.MolFromSmarts("[S]-[C](=[O])-[C]"))
        capidx = next(
            a.GetIdx()
            for a in m.GetAtomWithIdx(anchor[0]).GetNeighbors()
            if a.GetIdx() != anchor[1]
        )
        added = [j for j in range(m.GetNumAtoms()) if j not in (*anchor, capidx)]
        print("added", len(added), "samples", len(ids))
        for pid, ref, tree, prot, an in models:
            data = []
            best = -1
            strict = []
            mod = model(pid)
            lg = ligand(
                mod, {"7lj9": "D"}.get(pid, "A"), 1204 if pid == "6ui9" else 1201
            )
            ref5 = np.vstack([ref, lg["C2P"][0].pos.tolist()])
            idx5 = list(anchor) + [capidx]
            ox = cKDTree(
                coords(
                    [a for ch in mod for res in ch if res.name == "OAA" for a in res]
                )
            )
            for conf in m.GetConformers():
                u = conf.GetPositions()
                v = fit(u[list(anchor)], ref)(u)
                err = rms(v[list(anchor)], ref)
                d = tree.query(v[added])[0]
                data.append([err, d.min(), sum(d < 2.5), sum(d < 3)])
                if d.min() > best:
                    best = d.min()
                    pose = v
                    cid = conf.GetId()
                v5 = fit(u[idx5], ref5)(u)
                d5 = tree.query(v5[added])[0].min()
                ox5 = ox.query(v5[added])[0].min()
                strict.append([rms(v5[idx5], ref5), d5, min(d5, ox5)])
            a5 = np.array(strict)
            ok = a5[:, 0] < 0.25
            sensitive.append(
                [
                    name,
                    pid,
                    len(a5),
                    sum(ok),
                    sum(ok & (a5[:, 1] >= 2.5)),
                    sum(ok & (a5[:, 2] >= 2.5)),
                    sum(ok & (a5[:, 1] >= 3)),
                    sum(ok & (a5[:, 2] >= 3)),
                ]
            )
            new = Chem.Mol(m)
            new.RemoveAllConformers()
            new.AddConformer(m.GetConformer(cid))
            new.SetProp("_Name", name + " S-methyl probe (model) " + pid)
            for j, a in enumerate(pose):
                new.GetConformer().SetAtomPosition(j, a)
            writer.write(new)
            ar = np.array(data)
            rows.append(
                [
                    name,
                    pid,
                    len(ar),
                    np.median(ar[:, 0]),
                    np.median(ar[:, 1]),
                    best,
                    sum(ar[:, 1] >= 2.5),
                    sum(ar[:, 1] >= 3),
                    np.median(ar[:, 2]),
                    np.min(ar[:, 2]),
                ]
            )
x = pd.DataFrame(
    rows,
    columns="name PDB n median_RMS median_min best_min pass2.5 pass3 median_bad min_bad".split(),
)
print(x.round(3).to_string(index=False))
x.to_csv(O / "tail_model.tsv", sep="\t", index=False)
print(x.groupby("name")[["n", "pass2.5", "pass3"]].sum())
a5 = pd.DataFrame(sensitive, columns="name PDB n fitOK free25 ox25 free30 ox30".split())
print(a5.to_string(index=False))
print(a5.groupby("name").sum(numeric_only=True))
a5.to_csv(O / "tail_sensitivity.tsv", sep="\t", index=False)
