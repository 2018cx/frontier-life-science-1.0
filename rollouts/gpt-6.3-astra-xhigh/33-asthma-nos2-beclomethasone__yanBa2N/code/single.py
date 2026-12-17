from common import *
import h5py, scipy.sparse as sp, itertools

file = raw / "GSE193816_all_data_raw_counts.h5ad.gz"
with h5py.File(io.BytesIO(gzip.open(file).read()), "r") as h:
    a = h["obs"]
    d = pd.DataFrame(
        {c: a["__categories"][c].asstr()[:][a[c][:]] for c in a["__categories"]}
    )
    assert all((a[c][:] >= 0).all() for c in a["__categories"])
    g = pd.Index(h["var/_index"].asstr()[:])
    gi = h["var/gene_ids"].asstr()[:]
    print("NOS2 id", gi[g == "NOS2"])
    assert list(gi[g == "NOS2"]) == ["ENSG00000007171"]
    m = h["X"]
    mat = sp.csr_matrix(
        tuple(m[v][:] for v in ["data", "indices", "indptr"]), shape=m.attrs["shape"]
    )
    print(
        "dimensions",
        mat.shape,
        "nonzero",
        mat.nnz,
        "min/max",
        mat.data.min(),
        mat.data.max(),
    )
    assert np.all(mat.data == np.floor(mat.data))
assert set(d.Channel) == set(read(193816).title)
assert (d.id + "_" + d.phenotype + "_" + d["sample"] == d.Channel).all()
d["n"] = 1
d["UMI"] = mat.sum(axis=1, dtype=np.int64).A1
for gene in (
    nos
    + t2
    + markers
    + [
        "MUC5AC",
        "CCL26",
        "KRT8",
        "KRT18",
        "KRT14",
        "TP63",
        "KRT19",
        "TPPP3",
        "PIFO",
        "MUC5B",
        "BPIFA1",
        "SCGB3A1",
        "KRT4",
        "CD3D",
        "LYZ",
        "CD68",
    ]
):
    assert (g == gene).sum() == 1, gene
    d[gene] = mat[:, g.get_loc(gene)].toarray().ravel()
d["positive"] = (d.NOS2 > 0).astype(int)
d["class"] = np.where(d.cell_set_clean == "Epithelial cells", "epithelial", "other")
cols = (
    ["n", "UMI", "positive"] + nos + t2 + markers + ["MUC5AC", "CCL26", "CD3D", "LYZ"]
)


def pb(group):
    a = d.groupby(group)[cols].sum()
    a["cpm"] = a.NOS2 * 1e6 / a.UMI
    a["fraction"] = a.positive / a.n
    a["per_cell"] = a.NOS2 / a.n
    return a


p = pb(["cell_set_clean"])
print(
    "overall",
    p[["n", "UMI", "NOS2", "positive", "cpm", "fraction", "PTPRC", "EPCAM"]]
    .round(5)
    .to_string(),
)
print(
    "epithelial fractions NOS2,n,UMI",
    p.loc["Epithelial cells", ["NOS2", "n", "UMI"]] / p[["NOS2", "n", "UMI"]].sum(),
)
save(p, "cell_types")
keys = ["id", "phenotype", "sample"]
q = pb(keys + ["class"])
save(q, "sc_pb")
print(q[["n", "NOS2", "positive", "cpm", "fraction"]].unstack().round(3).to_string())
print(
    "per channel comparison E vs other:",
    (q.cpm.unstack().epithelial > q.cpm.unstack().other).sum(),
    len(q.cpm.unstack()),
)


def exact(delta, labels):
    n = sum(labels)
    r = np.asarray(delta)
    ts = []
    for i in itertools.combinations(range(len(r)), n):
        k = np.isin(np.arange(len(r)), i)
        ts.append(r[k].mean() - r[~k].mean())
    observed = r[labels].mean() - r[~labels].mean()
    return observed, np.mean(abs(np.array(ts)) >= abs(observed) - 1e-10), len(ts)


def test(z, tag):
    print(tag)
    print(z.round(3).to_string())
    labels = z.index.get_level_values("phenotype") == "AA"
    for v in ["Pre", "Ag"]:
        w = z[v].dropna()
        a = w.index.get_level_values("phenotype") == "AA"
        print(v, "difference AA-ANA, exact P, permutations", exact(w, a))
    for v in ["Pre", "Dil"]:
        w = (z.Ag - z[v]).dropna()
        a = w.index.get_level_values("phenotype") == "AA"
        print(
            "Ag minus",
            v,
            "AA, ANA means:",
            w[a].mean(),
            w[~a].mean(),
            "positive",
            sum(w > 0),
            "/",
            len(w),
            "interaction",
            exact(w, a),
        )


for v in ["epithelial", "other"]:
    s = q.xs(v, level="class")
    test(np.log2(1 + s.cpm).unstack(), v + " log2(CPM+1)")
    if v == "epithelial":
        test((s.fraction * 100).unstack(), v + " percent positive")
        test(np.log2(1 + s.loc[s.n >= 100, "cpm"]).unstack(), v + " >=100")
# Conservative within-epithelial sensitivity: select by markers without using NOS2 or T2 genes.
bas = d[["KRT5", "KRT14", "TP63"]].sum(axis=1)
cil = d[["FOXJ1", "PIFO", "TPPP3"]].sum(axis=1)
sec = d[["MUC5B", "SCGB1A1", "SCGB3A1", "BPIFA1"]].sum(axis=1)
d["phenogroup"] = np.select(
    [
        (cil > 0) & (bas == 0) & (sec == 0),
        (bas > 0) & (cil == 0) & (sec == 0),
        (sec > 0) & (cil == 0) & (bas == 0),
    ],
    ["cil_only", "bas_only", "sec_only"],
    default="other",
)
d = d[d["class"] == "epithelial"]
q = pb(keys + ["phenogroup"])
save(q, "sc_marker")
print(pb(["phenogroup"])[["n", "NOS2", "positive", "cpm", "fraction"]])
for v in ["cil_only", "bas_only", "sec_only"]:
    s = q.xs(v, level="phenogroup")
    z = np.log2(1 + s.cpm).unstack()
    print(v, "Ag minus Pre", (z.Ag - z.Pre).round(3).to_dict())
