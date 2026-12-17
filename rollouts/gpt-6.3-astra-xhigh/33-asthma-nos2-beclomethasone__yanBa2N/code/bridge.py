from common import *
import tarfile

# Transfer T2 and asthma transcriptional contrasts to an independent NOS2 gain-of-function experiment.
# Build with the 67472 study alone on Entrez array intersection. NOS2 excluded. No processing of outcomes to specify the score.
a, x = read(67472, True)
b, y = read(37058, True)
y = np.log2(y)
geneset = x.index.intersection(y.index).difference(["4843_at"])
x = x.loc[geneset]
y = y.loc[geneset]
x = x.T
y = y.T
q = pd.read_csv(
    raw / "Homo_sapiens.gene_info.gz",
    sep="\t",
    usecols=["GeneID", "Symbol", "dbXrefs"],
    dtype=str,
)
q["probe"] = q.GeneID + "_at"
q["ens"] = q.dbXrefs.str.extract(r"Ensembl:(ENSG\d+)")
names = q.set_index("probe").Symbol
print("available excluding NOS2", len(geneset))
# Learn scores using age/sex-adjusted t statistics, balanced 50 most elevated, 50 most suppressed.
for cond in ["high-low", "asthma-control"]:
    j = a.index[a["disease state"] == "asthma"] if cond == "high-low" else a.index
    A = a.loc[j]
    X = x.loc[j]
    group = (
        (A["th2 group"] == "high")
        if cond == "high-low"
        else A["disease state"] == "asthma"
    )
    mat = np.column_stack(
        [np.ones(len(A)), A.age.astype(float), A.gender == "male", group]
    )
    beta = np.linalg.lstsq(mat, X, rcond=None)[0]
    res = X - mat @ beta
    var = (res**2).sum(axis=0) / (len(A) - 4)
    t = beta[-1] / np.sqrt(np.linalg.inv(mat.T @ mat)[-1, -1] * var)
    for num in [50, 150]:
        up = t.nlargest(num).index
        down = t.nsmallest(num).index
        weights = pd.DataFrame({"t": t, "symbol": names.reindex(t.index)})
        save(weights.loc[up.union(down)], cond + str(num))
        print(cond, num, names.reindex(up[:8]).tolist())

        def sc(mat):
            return mat[up].mean(axis=1) - mat[down].mean(axis=1)

        z = sc(y)
        target = b.assign(score=z)
        k = (
            target[target["included in analysis"] == "Yes"]
            .groupby(["pathway", "batch"])
            .score.mean()
            .unstack()
        )
        d = k - k.loc["GFP"]
        print("per batch, mean:")
        print(d.assign(mean=d.mean(axis=1)).round(3))
        # test the score on a separate human IL13 experiment by Ensembl mapping
        idmap = q.dropna(subset="ens").drop_duplicates("probe").set_index("probe").ens
        dif = []
        for g in ["Control", "Asthma"]:
            mat = pd.read_csv(
                raw / f"GSE206510_{g}_IL13_over_unst.txt.gz",
                sep="\t",
                usecols=lambda c: c == "Identifier" or c.endswith("[normalized count]"),
                index_col=0,
                quoting=csv.QUOTE_NONE,
            )
            m1 = mat.index.intersection(idmap.reindex(up))
            m0 = mat.index.intersection(idmap.reindex(down))
            mat = np.log2(1 + mat)
            ss = mat.loc[m1].mean() - mat.loc[m0].mean()
            dif.extend(ss.values[1::2] - ss.values[0::2])
            assert all(
                l.split("_")[0] == r.split("_")[0] and "unst" in l and "IL13" in r
                for l, r in zip(ss.index[0::2], ss.index[1::2])
            )
        print(
            "IL13 validation sizes",
            len(m1),
            len(m0),
            "change",
            np.round(paired(dif), 4),
        )
# Check for coherent transcript effects of NOS2 beyond a T2-like pattern.
# Compare vector contrasts and independent A549 cytokine-conditioned inhibitor effects (inverse concordance expected if on-target).
y["batch"] = b.batch
y["pathway"] = b.pathway
means = y[b["included in analysis"] == "Yes"].groupby(["pathway", "batch"]).mean()
effect = means.loc["NOS2"] - means.loc["GFP"]
print("largest mean abs changes beyond target")
print(
    pd.DataFrame(
        {
            "symbol": names.reindex(effect.columns),
            "avg": effect.mean(),
            **{str(i): effect.loc[i] for i in effect.index},
        }
    )
    .sort_values("avg", key=abs, ascending=False)
    .head(12)
    .round(3)
)
m = read(280802)
data = {}
with tarfile.open(raw / "GSE280802_RAW.tar") as f:
    for t in f:
        data[t.name.split("_")[0]] = pd.read_csv(
            gzip.open(f.extractfile(t)), index_col=0, header=None, sep="\t"
        )[1]
z = pd.DataFrame(data)[m.index]
z = z[z.index.str.startswith("ENSG")]
z, sf = median_ratio(z)
z = z.loc[z.median(axis=1) >= 10]
z = np.log2(1 + z).T
z = z.groupby(m.treatment).mean()
x1 = z.loc["cytokine+1400W"] - z.loc["cytokines"]
x0 = z.loc["1400W only"] - z.loc["untreated"]


def match(s):
    return (
        s.reindex(idmap.loc[idmap.index.intersection(effect.columns)])
        .set_axis(idmap.index.intersection(effect.columns))
        .dropna()
    )


for name, s in [("cytokine", x1), ("basal", x0), ("interaction", x1 - x0)]:
    h = match(s)
    rs = {}
    for k in ["NOS2", "ATM", "BCL2", "GPX1", "IKBKB", "SIRT1"]:
        vv = (means.loc[k] - means.loc["GFP"]).mean().loc[h.index]
        rs[k] = round(st.spearmanr(vv, h)[0], 4)
    print("cross-study rho, descriptive only:", name, len(h), rs)
