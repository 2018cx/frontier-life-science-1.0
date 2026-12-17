from core import *

res = []
genes = [
    "PARP1",
    "PARP2",
    "PARG",
    "HPF1",
    "AIFM1",
    "MIF",
    "CASP3",
    "CASP7",
    "PARP9",
    "PARP12",
    "PARP14",
    "ISG15",
    "MX1",
    "IFIT1",
    "STAT1",
    "GAPDH",
    "ACTB",
]
x = pd.read_csv(next(raw.glob("*CaLu.txt")), sep="\t", low_memory=False)
z = x.loc[x.Species == "HUMAN"].set_index("Genes").filter(regex="^Genes.MaxLFQ.Unique_")
z.columns = z.columns.str.replace("Genes.MaxLFQ.Unique_", "", regex=False)
z = np.log2(z.where(z > 0))
z = z.sub(z.median(axis=0), axis=1)
print("LFQ", z.shape)
print(
    "LFQ duplicated in target panel", z.index[z.index.duplicated()].intersection(genes)
)
z = z.loc[~z.index.duplicated(keep=False)].reindex(genes)
z.to_csv(out / "LFQ.tsv", sep="\t")
for t in [2, 6, 10, 24]:
    for g in genes:
        a = z.loc[g].filter(regex="^SARS-CoV-2_" + str(t) + "h-")
        b = z.loc[g].filter(regex="^control_" + str(t) + "h-")
        assert len(a) == len(b) == 3
        res.append(dict(data="LFQ", t=t, g=g, test="vs_control", **wel(a, b)))
y = read("*genes_table.txt", low_memory=False)
m = pd.read_csv(next(raw.glob("*labelling_scheme*")), sep="\t")
print("unique peptides", y.loc["PARP1"].filter(like="Unique peptides").to_dict())
print("duplicate targets", y.index[y.index.duplicated()].intersection(genes))
y = y.loc[~y.index.duplicated(keep=False), m.Sample_ID].reindex(genes)
y.to_csv(out / "TMT.tsv", sep="\t")
for t, tm in zip([3, 24, 72, 168], ["3 hours", "1 day", "3 days", "7 days"]):
    sel = m.loc[m["Time after infection"] == tm]
    for g in genes:
        a = y.loc[
            g,
            sel.loc[sel.Condition.str.startswith("Infection: Ancestral"), "Sample_ID"],
        ]
        for label, cat in [("vs_control", "Controls:"), ("vs_UV", "Ancestral mock:")]:
            b = y.loc[g, sel.loc[sel.Condition.str.startswith(cat), "Sample_ID"]]
            assert len(a) == len(b) == 3
            res.append(dict(data="TMT", t=t, g=g, test=label, **wel(a, b)))
r = pd.DataFrame(res)
r["q"] = r.groupby(["data", "test"]).p.transform(bh)
r.to_csv(out / "protein.tsv", index=False, sep="\t")
print(
    r.query(
        'g=="PARP1" or (g in ["AIFM1","MIF","MX1","ISG15","PARP14","CASP3"] and t in [24,72,168] and test=="vs_control")'
    )
    .round(5)
    .to_string(index=False)
)
seq = "".join(Path("structure/P09874.fasta").read_text().splitlines()[1:])
print("PARP1", len(seq), "aa 211-220:", seq[210:220])
for acc in ["PXD021152", "PXD021402"]:
    p = pd.read_csv(raw / (acc + "_peptides.txt"), sep="\t", low_memory=False)
    p = p[(p["Reverse"] != "+") & (p["Potential contaminant"] != "+")]
    w = p[p.Proteins.str.contains("P09874", na=False)]
    print(
        acc,
        len(p),
        "P09874",
        w[["Sequence", "Start position", "End position", "PEP"]].to_dict("records"),
        "starts at G215:",
        p.Sequence.str.startswith(seq[214:221]).sum(),
    )
    print(
        "peptides matching PARP1",
        [(x, seq.index(x) + 1) for x in p.Sequence if x in seq],
    )
    if acc == "PXD021152":
        z = p.filter(regex="^Reporter intensity corrected ")
        z = np.log2(z.where(z > 0))
        z = z.sub(z.median(axis=0), axis=1)
        labels = pd.read_csv(next(raw.glob("PXD021152_*csv")), index_col=0)
        z.columns = [
            labels.columns[labels.loc["Channel Number"].astype(int) == i][0]
            for i in range(1, 17)
        ]
        q = z.loc[w.index[0]]
        print(
            "corrected N-terminus",
            wel(q.filter(regex="^24h_[ABC]$"), q.filter(regex="^24h_Mock")),
        )
