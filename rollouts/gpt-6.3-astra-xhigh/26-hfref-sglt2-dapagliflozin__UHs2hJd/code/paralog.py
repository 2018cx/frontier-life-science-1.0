from state import *
from scipy.optimize import least_squares
from scipy.spatial.transform import Rotation

# compare rigidly transferred LE6 with actual alternate ligand pockets; no minimization of receptor or scoring binding
rows = []
lookup = pd.read_table(out / "contacts.tsv")
ds = lookup.sort_values("d").drop_duplicates("n")
print(
    ds[ds.d <= 6]
    .query("SGLT2.str[0]!=SGLT1.str[0]", engine="python")
    .round(3)
    .to_string(index=False)
)
for code in ["7wmv", "7vsi", "8hg7", "8hdh", "8hb0", "7yni", "7ynj"]:
    for fitname, ids in [
        ("TM", core),
        ("pocket", pocket),
        ("conserved pocket", [n for n in pocket if s2[n - 1] == s1[mp[n] - 1]]),
    ]:
        mol, tr, rms, n = match(code, ids)
        A = atoms(mol)
        P = tr(np.array([pos(a) for r, a in A]))
        d = cdist(P, L)
        near = d.min(1) < 7
        A = [a for a, b in zip(A, near) if b]
        P = P[near]
        d = d[near]
        ix = np.where(d < 2.5)
        clashes = sorted(
            set([str(A[q][0].name) + str(A[q][0].seqid.num) for q in ix[0]])
        )
        names = []

        def md(ind, mask):
            rid = mp[ind] if code in ["7wmv", "7yni"] else ind
            keep = [r.seqid.num == rid for r, a in A]
            return round(d[keep][:, mask].min(), 2) if any(keep) else np.nan

        for ind, mask in [
            (95, parts == "benzyl/ethoxy"),
            (157, aryl),
            (283, sugar),
            (286, sugar),
            (287, sugar),
            (460, sugar),
        ]:
            names.append(md(ind, mask))
        # can tiny rigid-body translations/rotations remove very short contacts? restrained, no energetic model
        move = lambda a: (
            (L - L.mean(0)) @ Rotation.from_rotvec(a[:3]).as_matrix()
            + L.mean(0)
            + a[3:]
        )

        def loss(q):
            v = move(q)
            return np.r_[
                np.minimum(0, cdist(P, v) - 2.65).ravel() * 5, (v - L).ravel() * 0.2
            ]

        result = least_squares(loss, np.zeros(6), max_nfev=50)
        new = move(result.x)
        rows.append(
            [
                code,
                fitname,
                n,
                rms,
                d.min(),
                len(ix[0]),
                ",".join(clashes),
                *names,
                np.mean(((new - L) ** 2).sum(1)) ** 0.5,
                cdist(P, new).min(),
            ]
        )
        if code == "7wmv" and fitname == "pocket":
            for a, b in zip(*np.where(d < 3.0)):
                r, p = A[a]
                print("7wmv", r.name, r.seqid.num, p.name, l[b].name, round(d[a, b], 2))
            print(
                "7wmv native 1YI vs transferred LE6; heavy atoms within 1.5 A",
                [
                    (
                        group,
                        sum(
                            cdist(L[parts == group], tr(xyz(lig(mol, "1YI")))).min(1)
                            < 1.5
                        ),
                        sum(parts == group),
                    )
                    for group in np.unique(parts)
                ],
            )
df = pd.DataFrame(
    rows,
    columns=[
        "code",
        "fit",
        "n",
        "rms",
        "min",
        "n<2.5",
        "residues",
        "V95",
        "V157",
        "L283",
        "V286",
        "S287",
        "S460",
        "shift_rms",
        "newmin",
    ],
)
print(df.round(3).to_string(index=False))
df.to_csv(out / "transfers.tsv", sep="\t", index=False)
