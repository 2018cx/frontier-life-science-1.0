from common import *

seq = "".join((raw / "P00533.fasta").read_text().splitlines()[1:])
doses = [0, 3, 10, 30, 100, 300, 1000, 3000, 30000]
cols = ["Intensity " + (str(v) + "nM" if v else "DMSO") for v in doses]
out = []
for label, prefix in [
    ("panel", "Osimertinib_txt"),
    ("BT474", "Osimertinib_inBT474_txt"),
]:
    t = pd.read_csv(
        raw / (prefix + "_peptides.txt"),
        sep="\t",
        usecols=[
            "Sequence",
            "Proteins",
            "Reverse",
            "Potential contaminant",
            "Gene names",
        ]
        + cols,
    )
    t = t[
        t.Reverse.isna()
        & t["Potential contaminant"].isna()
        & ~t.Proteins.str.contains(";", na=True)
    ]
    t = t[t[cols[0]] > 0]
    t = t.rename(columns=dict(zip(cols, doses)))
    p = t[t.Proteins == "P00533"]
    assert all(k in seq for k in p.Sequence)
    print(label, p.shape, "all DMSO", t.shape)
    p[["Sequence"] + doses].to_csv(tab / (label + "_EGFR_peptides.csv"), index=False)
    total = t.groupby("Proteins")[doses].sum()
    ab = total.loc[t.Proteins.value_counts().loc[lambda s: s >= 5].index]
    ratio = ab.div(ab[0], axis=0)
    other = ratio.drop(index="P00533")
    rn = ratio.div(other.median())
    print("eligible proteins", len(ab))
    print("EGFR sums", total.loc["P00533"].tolist())
    print(
        "all proteins, at 300 nM med + IQR",
        other[300].quantile([0.25, 0.5, 0.75]).to_list(),
    )
    print("other with >= 75% loss", sum(other[300] <= 0.25), "of", len(other))
    for d in doses:
        nz = p[p[d] > 0]
        rat = nz[d] / nz[0]
        out.append(
            dict(
                label=label,
                nM=d,
                detected=len(nz),
                base=len(p),
                sumRatio=ratio.at["P00533", d],
                otherMedian=other[d].median(),
                normalized=rn.at["P00533", d],
                rank=ratio[d].rank().at["P00533"],
                pairedMedian=rat.median(),
                nDown=(rat < 1).sum(),
            )
        )
    rec = (
        t[["Proteins", "Gene names"]].drop_duplicates("Proteins").set_index("Proteins")
    )
    print(
        "other examples",
        ratio.join(rec)
        .sort_values(300)[["Gene names", 30, 100, 300, 1000]]
        .head(7)
        .round(3)
        .to_string(),
    )
    print(
        "controls",
        ratio.join(rec)
        .loc[
            lambda x: x["Gene names"].isin(
                ["EGFR", "ERBB2", "MAPK1", "CDK2", "GAPDH", "SRC", "AKT1"]
            )
        ][["Gene names", 30, 100, 300, 1000]]
        .round(3)
        .to_string(),
    )
    ratio.join(rec).to_csv(tab / (label + "_kinobeads.csv"))
a = pd.DataFrame(out)
a.to_csv(tab / "competition.csv", index=False)
print(a.round(4).to_string(index=False))
