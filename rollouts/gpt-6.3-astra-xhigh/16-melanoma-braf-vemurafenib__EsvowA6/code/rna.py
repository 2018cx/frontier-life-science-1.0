from fetch import D, A
import pandas as pd, numpy as np, csv, gzip, itertools
from scipy.stats import spearmanr, binomtest

T = A / "tables"
panels = {
    "ERK": "DUSP4 DUSP5 DUSP6 SPRY2 SPRY4 ETV1 ETV4 ETV5 FOSL1",
    "cycle": "MKI67 TOP2A PCNA MCM2 MCM5 CCNB1 CDC20",
    "house": "TBP PPIA RPLP0 RPL13A HPRT1",
    "lineage": "MLANA MITF TYR SOX10 PMEL",
    "immune": "PTPRC CD3D CD3E CD68",
}
panels = {k: v.split() for k, v in panels.items()}
genes = ["BRAF"] + sum(panels.values(), [])
rng = np.random.default_rng(300)


def norm(x):
    x = x.groupby(level=0).sum()
    lx = np.log(x[(x > 0).all(axis=1)])
    sf = np.exp(lx.sub(lx.mean(axis=1), axis=0).median())
    print("count matrix", x.shape, "size factors", sf.round(2).values)
    return np.log2(x / sf + 1)


def score(x):
    return pd.DataFrame({k: x.reindex(v).mean() for k, v in panels.items()})


def show(x, name):
    print(name, "missing", set(genes) - set(x.index))
    x.reindex(genes).to_csv(T / (name + "_genes.csv"))
    score(x).to_csv(T / (name + "_scores.csv"))


def compare(x, ctrl, test, label):
    c = x.filter(regex=ctrl)
    t = x.filter(regex=test)
    d = t.mean(axis=1) - c.mean(axis=1)
    print(
        label,
        c.shape[1],
        t.shape[1],
        score(d.to_frame()).iloc[0].round(3).to_dict(),
        "BRAF",
        round(d.get("BRAF", np.nan), 3),
    )
    print("ERK genes", d.reindex(panels["ERK"]).round(2).values)
    sc = score(pd.concat([c, t], axis=1)).ERK.values
    print("ERK score by replicate", sc.round(2))
    null = []
    for sub in itertools.combinations(range(len(sc)), len(c.columns)):
        mask = np.isin(np.arange(len(sc)), sub)
        null.append(sc[~mask].mean() - sc[mask].mean())
    print(
        "label permutation 2-sided", np.mean(abs(np.array(null)) >= abs(null[0]) - 1e-8)
    )
    return d


x = pd.read_csv(D / "Hermes.gz", sep="\t", index_col=0).filter(regex="^Hermes1\\.")
ids = (
    pd.read_csv(D / "hgnc.txt", sep="\t", usecols=["ensembl_gene_id", "symbol"])
    .dropna()
    .drop_duplicates("ensembl_gene_id")
    .set_index("ensembl_gene_id")
    .symbol
)
x.index = x.index.str.split(".").str[0].map(ids)
x = norm(x)
show(x, "Hermes")
gain = compare(x, "pLGH", "BRAF", "V600E-GFP")
for line in ["COLO858", "MMACSF"]:
    x = np.log2(
        pd.read_csv(D / (line + ".gz"), sep="\t", index_col=0).groupby(level=0).mean()
        + 1
    )
    show(x, line)
    for t in ["24h", "48h"]:
        compare(x, "DMSO", t, line + " " + t)
x = norm(
    pd.read_csv(D / "A375.gz", sep="\t", index_col="gene_symbol").filter(
        regex="^read_count"
    )
)
show(x, "A375")
compare(x, "A375NC", "Vem", "A375 post washout")
compare(x, "A375NC", "CDDP", "A375 cisplatin post washout")


def array(n, platform):
    with gzip.open(D / f"GPL{platform}.gz", "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                break
        a = (
            pd.read_csv(
                f,
                sep="\t",
                usecols=["ID", "Gene symbol"],
                index_col=0,
                comment="!",
                quoting=3,
            )
            .iloc[:, 0]
            .dropna()
        )
        a = a[~a.str.contains("///")]
    with gzip.open(D / f"GSE{n}.gz", "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_title"):
                names = next(csv.reader([line], delimiter="\t"))[1:]
            if line.startswith("!series_matrix_table_begin"):
                break
        dat = pd.read_csv(f, sep="\t", index_col=0, comment="!")
        print(n, dat.shape, dat.iloc[:, 0].quantile([0, 0.5, 0.99, 1]).values)
        pd.DataFrame({"GSM": dat.columns, "sample": names}).to_csv(
            T / f"{n}_key.csv", index=False
        )
        dat.columns = names
        print(
            "probes ERK",
            a[a.index.isin(dat.index) & a.isin(panels["ERK"])].value_counts().to_dict(),
        )
        x = dat.groupby(a).median()
        show(x, str(n))
        return x


x = array(99898, 10558)
s = score(x)
s[["id", "stage", "drug"]] = [k.split()[1:] for k in s.index]
s = s.set_index(["id", "drug", "stage"])
for stage in ["EDT", "PROG"]:
    ch = s.xs(stage, level="stage") - s.xs("PRE", level="stage")
    ch = ch.dropna()
    print(stage, "minus PRE")
    print(ch.round(3).to_string())
    ch.to_csv(T / f"{stage}.csv")
    print("all treatments sign", binomtest((ch.ERK < 0).sum(), len(ch)).pvalue)
for patient in ["10", "12"]:
    u = x.filter(regex="Patient " + patient + " ")
    print(
        u.reindex(panels["ERK"])
        .sub(u.reindex(panels["ERK"]).iloc[:, 0], axis=0)
        .round(2)
        .to_string()
    )
if (D / "GPL14951.gz").exists():
    y = array(141484, 14951)
    s = score(y)
    s["patient"] = [k.split("_")[-1] for k in s.index]
    d = s[s.index.str.startswith("post")].set_index("patient") - s[
        s.index.str.startswith("pre")
    ].set_index("patient")
    print("post minus pre (timing uncertain)", d.round(2))
    d.to_csv(T / "141484_diff.csv")
a = np.log2(array(136615, 570).clip(lower=1))
show(a, "136615_log2")
a.columns = a.columns.str.removeprefix("A375_")
comps = {
    "BRAF_KD": ("siBRAF_Normal", "siCont_Normal"),
    "ATF4_KD": ("siATF4_Normal", "siCont_Normal"),
    "VEM_siCtrl": ("siCont_VEM", "siCont_DMSO"),
    "VEM_6h": ("VEM_6h", "CONTROL_6h"),
    "VEM_16h": ("VEM_16h", "CONTROL_16h"),
    "AT9283_6h": ("AT_6h", "CONTROL_6h"),
}
e = pd.DataFrame({k: a[w] - a[v] for k, (w, v) in comps.items()})
e.to_csv(T / "perturbations.csv.gz")
print("136615: genes", len(e))
print(e.reindex(["BRAF"] + panels["ERK"]).round(2).to_string())
print(score(e).round(3).to_string())
print("whole transcriptome rho (siATF4 shares reference with siBRAF)")
print(e.corr(method="spearman").BRAF_KD.round(3))
