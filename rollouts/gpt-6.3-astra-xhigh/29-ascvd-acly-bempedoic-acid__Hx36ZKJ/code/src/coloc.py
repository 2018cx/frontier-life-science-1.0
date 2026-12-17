from harmonize import *

x = pd.read_table(O / "ACLY.tsv").query("dist<=250000 and not pal")
genes = {
    a["id"]: a["external_name"]
    for a in json.load(open(R / "genes.json"))
    if a["biotype"] == "protein_coding"
    and a["start"] <= 42030551
    and a["end"] >= 41766916
}
tissues = pd.read_table(R / "r7.tsv").set_index("dataset_id")
print(genes)


def labf(b, se, w):
    r = w * w / (w * w + se * se)
    return (0.5 * (np.log1p(-r) + r * (b / se) ** 2)).to_numpy()


def coloc(u, v, p=1e-5):
    a = logsumexp(u)
    b = logsumexp(v)
    h = logsumexp(u + v)
    d = a + b + np.log1p(-np.exp(min(-1e-15, h - a - b)))
    return softmax(
        [0, np.log(1e-4) + a, np.log(1e-4) + b, np.log(1e-8) + d, np.log(p) + h]
    )


w = {"x": 0.02, "c": 0.04, "f": 0.04, "n": 0.02, "e": 0.2}
out = []
exact = []


def co(y, l, r, t="GWAS", g="region"):
    for win in [100000, 250000]:
        a = y[y.dist <= win].dropna(subset=[l, r, "s" + l, "s" + r])
        if len(a) < 50:
            continue
        u, v = [labf(a[j], a["s" + j], w[j]) for j in [l, r]]
        h = coloc(u, v)
        out.append(
            [
                t,
                g,
                l + r,
                win,
                len(a),
                a.loc[a["p" + r].idxmin(), "rs"],
                a["p" + r].min(),
                *h,
                coloc(u, v, 1e-6)[-1],
                coloc(u, v, 1e-7)[-1],
                a.rs.iloc[np.argmax(u + v)],
            ]
        )


for l, r in [("x", "c"), ("n", "f"), ("c", "f")]:
    co(x, l, r)
for file in R.glob("QTD*.txt.gz"):
    t = file.name.split(".")[0]
    tissue = tissues.loc[t, "sample_group"]
    eq = load(t)
    eq = eq[(eq.type == "SNP") & eq.gene_id.isin(genes)]
    print(t, tissue, tissues.loc[t, "sample_size"], eq.an.max())
    for gene, j in eq.groupby("gene_id"):
        y = x.merge(
            j.rename(
                columns={
                    "position": "pos",
                    "beta": "e",
                    "se": "se",
                    "pvalue": "pe",
                    "ref": "refq",
                    "alt": "altq",
                }
            ).drop_duplicates("pos", keep=False),
            on="pos",
        )
        flip = (y.alt == y.refq) & (y.ref == y.altq)
        same = (y.alt == y.altq) & (y.ref == y.refq)
        y.loc[flip, "e"] *= -1
        y = y[(same | flip) & (y.se > 0)].copy()
        for l in ["x", "c"]:
            co(y, l, "e", tissue, genes[gene])
        exact.append(
            y[y.rs.isin(["rs13412", "rs12952040", "rs41283425", "rs2304497"])][
                ["rs", "pos", "alt", "e", "se", "pe", "an", "x", "c"]
            ].assign(tissue=tissue, gene=genes[gene])
        )
a = pd.DataFrame(
    out,
    columns="tissue gene pair window N lead2 P2 H0 H1 H2 H3 H4 H4m6 H4m7 shared".split(),
)
a.to_csv(O / "coloc.tsv", sep="\t", index=False)
b = pd.concat(exact)
b.to_csv(O / "eqtl.tsv", sep="\t", index=False)
print(
    a.query('tissue=="GWAS" or (gene=="ACLY" and window==100000)')
    .round(7)
    .to_string(index=False)
)
print("strongest neighboring H4")
print(
    a.query('window==100000 and gene!="ACLY" and pair=="xe"')
    .nlargest(6, "H4")
    .round(6)
    .to_string(index=False)
)
print(
    b.query(
        'tissue=="liver" and gene=="ACLY" or gene=="ACLY" and tissue=="artery_coronary"'
    ).to_string(index=False)
)
print(b.query('tissue=="liver"').nsmallest(6, "pe").to_string(index=False))
print("sensitivity")
print(
    a.query('gene=="ACLY" and window==250000')[["tissue", "pair", "N", "H4", "H4m6"]]
    .round(6)
    .to_string(index=False)
)
