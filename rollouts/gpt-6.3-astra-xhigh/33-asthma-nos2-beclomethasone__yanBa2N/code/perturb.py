from common import *
import tarfile, itertools

# Paired interventions
for exp in ["IL13", "allergen"]:
    if exp == "IL13":
        ds = []
        for grp in ["Control", "Asthma"]:
            x = pd.read_csv(
                raw / f"GSE206510_{grp}_IL13_over_unst.txt.gz",
                sep="\t",
                usecols=lambda c: c == "Identifier" or c.endswith("[normalized count]"),
                index_col=0,
                quoting=csv.QUOTE_NONE,
            )
            x = sel(x)
            x["donor"] = x.index.str.split("_").str[0]
            x["post"] = x.index.str.contains("IL13")
            x["grp"] = grp
            ds.append(x)
        x = pd.concat(ds)
        x[genes] = np.log2(1 + x[genes])
        print("206510", x[["donor", "post", "grp", "NOS2"]].to_string())
    else:
        m = read(264325)
        m = m[m["pass-filter"] == "TRUE"].copy()
        q = pd.read_csv(raw / "GSE264325_P337_BE_counts_norm.csv.gz", index_col=0)
        assert set(m.description) == set(q.columns)
        x = m.join(sel(q), on="description")
        x["post"] = x.visit.str.contains("post")
        print("264325", len(x), x.donor.nunique())
    keep = [k for k in genes if k in x]
    assert not x.duplicated(["donor", "post"]).any()
    z = x[x.post].set_index("donor")[keep] - x[~x.post].set_index("donor")[keep]
    z = z.dropna()
    res = pd.DataFrame(
        [paired(z[g]) for g in keep],
        columns="n mean lo hi Wilcoxon positive".split(),
        index=keep,
    )
    print(
        exp,
        res.loc[res.index.intersection(nos + t2 + ["CCL26", "GAPDH", "EPCAM", "PTPRC"])]
        .round(5)
        .to_string(),
    )
    print("median", z.NOS2.median())
    save(x, exp)
    save(z, exp + "_delta")
    save(res, exp + "_summary")
    if exp == "IL13":
        print(
            z.join(x[x.post].set_index("donor").grp)
            .groupby("grp")
            .NOS2.agg(["count", "mean", "median", lambda v: (v > 0).sum()])
        )
    else:
        print("only batch1 pairs", paired(z.drop(index="MA1092").NOS2))
    # Randomization/exchangeability diagnostic on the mean donor-level change for IL13
    if len(z) <= 12:
        perm = np.array(list(itertools.product([-1, 1], repeat=len(z))))
        print(
            "exact sign flips", np.mean(abs(perm @ z.NOS2) >= abs(z.NOS2.sum()) - 1e-9)
        )
# Bronchial epithelial gain-of-function: respect submitted QC and average within batch and arm.
m = array(37058)
save(m, "overexpression")
print(
    "GFP vs NOS2",
    m[m.pathway.isin(["NOS2", "GFP"])][
        ["pathway", "batch", "included in analysis", "NOS2"]
    ].to_string(),
)
keep = [i for i in genes if i in m]
m["T2mean"] = m[t2].mean(axis=1)
infl = ["IL6", "CXCL8", "CXCL1", "CXCL2", "CCL2", "CXCL10"]
m["inflammatory"] = m[infl].mean(axis=1)
keep += ["T2mean", "inflammatory"]
for label, q in [("QC", m[m["included in analysis"] == "Yes"]), ("all", m)]:
    b = q.groupby(["pathway", "batch"])[keep].mean()
    delta = b.loc["NOS2"] - b.loc["GFP"]
    print(label, "NOS2 vs GFP per batch")
    print(
        delta[nos + t2 + ["T2mean", "CCL26", "inflammatory"] + infl]
        .round(3)
        .to_string()
    )
    print("means", delta.mean().round(3).to_dict())
    print("control vectors, mean differences from GFP")
    print(
        pd.DataFrame(
            {k: (b.loc[k] - b.loc["GFP"]).mean() for k in b.index.levels[0]}
        ).T[["NOS2", "T2mean", "CCL26", "inflammatory"]]
    )
    save(delta, label + "batch_deltas")
# A549 raw HTseq counts, deliberately not treating replicate numbers as paired subjects.
m = read(280802)
data = {}
with tarfile.open(raw / "GSE280802_RAW.tar") as f:
    for t in f:
        data[t.name.split("_")[0]] = pd.read_csv(
            gzip.open(f.extractfile(t)), index_col=0, header=None, sep="\t"
        )[1]
x = pd.DataFrame(data)[m.index]
x = x[x.index.str.startswith("ENSG")]
assert not x.isna().any().any() and x.index.is_unique
print("A549", x.shape, "raw assigned", x.sum().min(), x.sum().max())
print("raw NOS2:", x.loc["ENSG00000007171"].to_list())
z, sf = median_ratio(x)
print("size factors", sf.round(3).tolist())
a = m.join(np.log2(sel(z) + 1))
a["cyt"] = a.treatment.str.contains("cytokine").astype(int)
a["inh"] = a.treatment.str.contains("1400W").astype(int)
a["infl"] = a[infl].mean(axis=1)
save(a, "A549")
print(
    a.groupby(["cyt", "inh"])[nos + t2 + infl + ["infl", "GAPDH"]]
    .mean()
    .round(3)
    .to_string()
)
for gene in nos + t2 + infl + ["infl", "GAPDH"]:
    reg(a, gene, "cyt:inh", "cyt + inh")
for c, b in a.groupby("cyt"):
    print("cytokines", c)
    reg(b, "infl", "inh")
    reg(b, "NOS2", "inh")
