from fetch import raw
import pandas as pd, numpy as np, zipfile, gzip, io, csv, tarfile, scipy.stats as st
from pathlib import Path

T = Path("/app/analysis/tables")
genes = [
    "SLC5A2",
    "SLC5A1",
    "NPPB",
    "NPPA",
    "TNNT2",
    "PDZK1IP1",
    "LRP2",
    "SLC34A1",
    "SLC9A3",
    "NPHS1",
    "UMOD",
    "SLC2A2",
    "CUBN",
    "AQP2",
    "ATP1A1",
    "SLC12A1",
    "SLC2A4",
]


def select(f, k, skip=0):
    with gzip.open(raw / f, "rt") as stream:
        for i in range(skip):
            next(stream)
        head = next(stream)
        data = [l for l in stream if l.split("\t", k + 1)[k] in genes]
        return pd.read_table(io.StringIO(head + "".join(data)))


def hpa():
    for fn in [
        "rna_single_cell_cluster",
        "ms_tissue_sample_data",
        "dvp",
        "rna_single_cell_type",
    ]:
        dst = T / (fn + ".tsv")
        if not dst.exists():
            z = zipfile.ZipFile(raw / (fn + ".zip"))
            f = z.open(z.namelist()[0])
            r = re.compile(
                b"^[^\t]+\t(?:" + b"|".join(i.encode() for i in genes) + b")\t"
            )
            o = open(dst, "wb")
            o.write(f.readline())
            o.writelines(l for l in f if r.match(l))
            o.close()
    a = pd.read_table(T / "rna_single_cell_cluster.tsv")
    meta = pd.read_table(raw / "clusters.zip")
    d = a.merge(meta, on=["Tissue", "Cluster", "Cell type"], validate="m:1")
    print("HPA clusters input matched", len(a), len(d))
    for tissue, cell in [
        ("heart muscle", "cardiomyocytes"),
        ("heart muscle", None),
        ("kidney", "proximal tubule cells"),
        ("kidney", "podocytes"),
        ("kidney", None),
    ]:
        q = d[d.Tissue == tissue]
        q = q if cell == None else q[q["Cell type"] == cell]
        print(
            tissue,
            cell,
            "n clusters,cells",
            q.Cluster.nunique(),
            q[q["Gene name"] == "SLC5A2"]["Cell count"].sum(),
        )
        print(
            q[
                q["Gene name"].isin(
                    [
                        "SLC5A1",
                        "SLC5A2",
                        "LRP2",
                        "PDZK1IP1",
                        "TNNT2",
                        "SLC9A3",
                        "SLC2A2",
                    ]
                )
            ]
            .groupby("Gene name")
            .agg(
                reads=("Read count", "sum"),
                low=("nCPM", "min"),
                median=("nCPM", "median"),
                high=("nCPM", "max"),
            )
            .to_string()
        )
    a = pd.read_table(T / "rna_single_cell_type.tsv")
    print(a[a["Gene name"] == "SLC5A2"].nlargest(7, "nCPM").to_string(index=False))
    for f in ["ms_tissue_sample_data", "dvp"]:
        y = pd.read_table(T / (f + ".tsv"))
        print(f, y.iloc[:, 3].unique())
        y = y[
            y["Gene name"].isin(
                ["SLC5A2", "SLC5A1", "SLC34A1", "LRP2", "NPHS1", "TNNT2", "ATP1A1"]
            )
        ]
        sub = y[
            y.iloc[:, 3].str.contains(
                "heart|kidney|tubule|glomeruli|cardiomyocyte|collecting duct"
            )
        ]
        print(
            sub.groupby([sub.columns[3], "Gene name"])
            .Intensity.agg(["count", "size", "median"])
            .round(1)
            .to_string()
        )
        print(
            "SLC5A2 nonmissing",
            y[(y["Gene name"] == "SLC5A2") & y.Intensity.notna()]
            .iloc[:, 3]
            .value_counts()
            .to_dict(),
        )


def gtex():
    a = (
        select(next(raw.glob("GTEx*median*")), 1, 2)
        .set_index("Description")
        .drop(columns="Name")
        .T
    )
    print("tissues", len(a))
    print(a.SLC5A2.nlargest(8))
    print(
        a.loc[
            a.index.str.contains(
                "Heart|Kidney|Intestine|Liver|Muscle|Adipose|Artery|Blood|Lung"
            ),
            ["SLC5A2", "SLC5A1", "PDZK1IP1", "SLC2A2", "TNNT2"],
        ].to_string()
    )
    a.to_csv(T / "gtex.tsv", sep="\t")
    b = {}
    for f in raw.glob("gene_tpm_v10*"):
        q = select(f, 1, 2).set_index("Description").drop(columns="Name").T
        q.index = ["-".join(u.split("-")[:2]) for u in q.index]
        q = q.groupby(level=0).median()
        b[f.name.split("v10_")[1].split(".")[0]] = q
        print(f.name, len(q))
        print(q[["SLC5A2", "SLC5A1", "PDZK1IP1", "TNNT2"]].describe().round(4))
        print("SLC5A2 >=1, >0", sum(q.SLC5A2 >= 1), sum(q.SLC5A2 > 0))
    x = b["kidney_cortex"].SLC5A2
    y = b["heart_left_ventricle"].SLC5A2
    v = pd.concat([x, y], axis=1, keys=["cortex", "LV"]).dropna()
    rng = np.random.default_rng(179)
    di = (v.cortex - v.LV).values
    print(
        "ratio of medians",
        x.median() / y.median(),
        "paired n/positive/delta",
        len(v),
        sum(di > 0),
        np.median(di),
        "CI bootstrap",
        np.quantile(
            np.median(rng.choice(di, (20000, len(di))), axis=1), [0.025, 0.975]
        ),
        "sign p",
        st.binomtest(sum(di > 0), len(di)).pvalue,
    )
    pd.concat(b).to_csv(T / "gtex_donors.tsv", sep="\t")


if __name__ == "__main__":
    import re

    hpa()
    gtex()
