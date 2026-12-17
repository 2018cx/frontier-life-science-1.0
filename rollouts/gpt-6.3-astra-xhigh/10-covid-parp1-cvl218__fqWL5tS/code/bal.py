from core import *
import h5py, io, tarfile
from scipy.sparse import csc_matrix

m = meta(145926).set_index("gsm")
samples = []
q = []
pseudobulk = {}
genesets = {
    "myeloid": "LST1 TYROBP FCER1G CTSS CD68 CSF1R C1QA MARCO",
    "T_NK": "CD3D CD3E TRAC CD247 NKG7 GNLY KLRD1",
    "B": "CD79A MS4A1 CD79B MZB1 JCHAIN",
    "epithelial": "EPCAM KRT8 KRT18 KRT19 KRT5",
    "PMN": "FCGR3B CSF3R CXCR2 CEACAM8",
}
with tarfile.open(raw / "GSE145926_RAW.tar") as t:
    for e in t:
        if not e.name.endswith(".h5"):
            continue
        gsm, pat = e.name.split("_")[:2]
        group = m.loc[gsm, "patient group"].split()[0]
        assert pat + " " in m.loc[gsm, "title"]
        with h5py.File(io.BytesIO(t.extractfile(e).read())) as f:
            g = f["matrix"]
            gn = pd.Index(g["features/name"].asstr()[:])
            a = csc_matrix(
                (g["data"][:], g["indices"][:], g["indptr"][:]),
                shape=g["shape"][:],
                dtype=np.int64,
            )
        if not samples:
            print("gene symbols:", len(gn), len(gn.unique()))
        n = a.sum(0).A1
        nf = np.diff(a.indptr)
        mt = a[gn.str.startswith("MT-")].sum(0).A1 / np.maximum(n, 1)
        ok = (nf >= 300) & (nf <= 6000) & (mt < 0.2) & (n >= 500)

        def mat(gs):
            return a[gn.isin(gs.split())].toarray()

        mk = np.stack([(mat(gs) > 0).sum(0) for gs in genesets.values()])
        top = mk.argmax(0)
        clean = (mk >= 2).sum(0) == 1
        my = clean & (top == 0)
        tk = clean & (top == 1)
        resident = (mat("FABP4 PPARG MARCO INHBA") > 0).sum(0) >= 1
        mono = (mat("FCN1 VCAN S100A8 S100A9") > 0).sum(0) >= 2
        samples.append(pat)
        print(
            pat,
            group,
            "raw",
            a.shape[1],
            "QC",
            ok.sum(),
            "my",
            sum(my & ok),
            "T_NK",
            sum(tk & ok),
            flush=True,
        )
        for key, mask in [
            ("all", ok),
            ("my", my & ok),
            ("T_NK", tk & ok),
            ("resident", my & ok & resident & ~mono),
            ("infiltrating", my & ok & mono & ~resident),
            (
                "my_strict",
                my & ok & (nf >= 500) & (nf <= 4500) & (mt < 0.1) & (mk[0] >= 3),
            ),
        ]:
            if not mask.sum():
                continue
            v = a[:, mask].sum(axis=1).A1
            w = pd.Series(v, index=gn).rename(index=alias).groupby(level=0).sum()
            pseudobulk[pat, key] = w
            q.append(
                dict(
                    pat=pat,
                    gsm=gsm,
                    group=group,
                    gate=key,
                    n=mask.sum(),
                    n_raw=len(ok),
                    umis=w.sum(),
                    P1=w["PARP1"],
                    median_genes=np.median(nf[mask]),
                    detected=(mat("PARP1")[:, mask] > 0).mean(),
                )
            )
meta1 = pd.DataFrame(q)
meta1.to_csv(out / "BAL_QC.tsv", sep="\t", index=False)
d = pd.DataFrame(pseudobulk).fillna(0)
d.to_csv(out / "BAL_counts.tsv.gz", sep="\t")
assert len(samples) == 12
res = []
z = []
for gate, mx in meta1[meta1.n >= 50].groupby("gate"):
    mx = mx.set_index("pat")
    y = d.xs(gate, axis=1, level=1)[mx.index]
    a = scores(np.log2(y.div(y.sum(), axis=1) * 1e6 + 1).T)
    a["P1_ratio"] = normalize(y)["PARP1"]
    z.append(mx.join(a))
    for name, i1, i0 in [
        ("cases", ["mild", "severe"], ["healthy"]),
        ("severity", ["severe"], ["mild"]),
    ]:
        b = a.loc[mx.group.isin(i1)]
        c = a.loc[mx.group.isin(i0)]
        if min(len(b), len(c)) < 2:
            continue
        vals = pd.concat([b, c])[endpoints + ["P1_ratio"]]
        diff = vals.iloc[: len(b)].mean() - vals.iloc[len(b) :].mean()
        V = vals.to_numpy()
        comb = list(itertools.combinations(range(len(vals)), len(b)))
        means = np.array([V[list(i)].mean(0) for i in comb])
        truth = np.abs(means[0] - V.mean(0))
        p = (np.abs(means - V.mean(0)) >= truth - 1e-10).mean(0)
        for j, g in enumerate(diff.index):
            loo = [
                np.delete(b[g].values, i).mean() - c[g].mean() for i in range(len(b))
            ] + [b[g].mean() - np.delete(c[g].values, i).mean() for i in range(len(c))]
            res.append(
                dict(
                    gate=gate,
                    test=name,
                    g=g,
                    n1=len(b),
                    n0=len(c),
                    b=diff[g],
                    p=p[j],
                    loo_min=min(loo),
                    loo_max=max(loo),
                )
            )
r = pd.DataFrame(res)
r["q"] = r.groupby(["gate", "test"]).p.transform(bh)
r.to_csv(out / "BAL.tsv", sep="\t", index=False)
z = pd.concat(z)
z.to_csv(out / "BAL_samples.tsv", sep="\t")
print("totals", meta1.groupby("gate").agg({"n": "sum", "P1": "sum", "n_raw": "sum"}))
print(
    z.query('gate=="my"')[
        [
            "group",
            "n",
            "umis",
            "P1",
            "PARP1",
            "IFN",
            "Inflam",
            "IFN_PARPs",
            "Cycle",
            "AIFM1",
        ]
    ]
    .round(2)
    .to_string()
)
print(
    r.query(
        'g=="PARP1" or (gate=="my" and g in ["IFN","Inflam","IFN_PARPs","P1_ratio","AIFM1","MIF","PARG","Caspase","Cycle"])'
    )
    .round(4)
    .to_string(index=False)
)
