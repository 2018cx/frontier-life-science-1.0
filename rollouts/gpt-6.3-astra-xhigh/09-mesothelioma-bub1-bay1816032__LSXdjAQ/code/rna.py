from panels import *
import os, pandas as pd, numpy as np
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

os.chdir("/app/analysis")
np.set_printoptions(precision=4)
ann = (
    pd.read_csv("raw/hgnc.tsv", sep="\t", usecols=["ensembl_gene_id", "symbol"])
    .dropna()
    .drop_duplicates("ensembl_gene_id")
    .set_index("ensembl_gene_id")
    .symbol
)
frames = []
lines = ["H2052", "H2452", "H28"]
for line in lines:
    a = pd.read_csv(
        "raw/GSE292620_" + line + "_counts.txt.gz",
        sep="\t",
        skiprows=1,
        usecols=[0, 6, 7, 8, 9],
    )
    a = a.dropna().set_index("Geneid")
    assert a.index.str.startswith("ENSG").all() and (a.values % 1 == 0).all()
    a.columns = [x[2:-4] for x in a.columns]
    frames.append(a.astype(int))
    print(line, a.shape, a.columns.tolist(), a.loc["ENSG00000169679.15"].values)
y = pd.concat(frames, axis=1).T
assert y.notna().all().all()
y = y.loc[:, (y >= 10).sum(0) >= 4]
print("retained", y.shape)
meta = pd.DataFrame(
    {
        "cell": [x.split("_")[0] for x in y.index],
        "arm": ["Ren" if "Ren" in x else "KO" for x in y.index],
    },
    index=y.index,
)
dds = DeseqDataSet(
    counts=y,
    metadata=meta,
    design="~cell + arm",
    n_cpus=3,
    quiet=True,
    refit_cooks=False,
)
dds.deseq2()
ds = DeseqStats(
    dds, contrast=["arm", "KO", "Ren"], independent_filter=False, n_cpus=3, quiet=True
)
ds.summary()
results = ds.results_df.copy()
results["symbol"] = results.index.str.split(".").str[0].map(ann)
norm = pd.DataFrame(dds.layers["normed_counts"], index=y.index, columns=y.columns)
print("size factors", dds.obs["size_factors"].values)
for cell in lines:
    p = norm[meta.cell == cell]
    ko = p[p.index.str.contains("_g")]
    ct = p[p.index.str.contains("_Ren")]
    results[cell] = np.log2((ko.mean() + 0.5) / (ct.mean() + 0.5))
    print(
        cell,
        "normalized BUB1",
        p["ENSG00000169679.15"].values,
        "within-pair correlations",
        [round(np.log2(z + 1).T.corr().iloc[0, 1], 4) for z in [ko, ct]],
    )
results.to_csv("RNA_DE.tsv", sep="\t")
norm.to_csv("RNA_normalized.tsv", sep="\t")
r = results.dropna(subset=["symbol"]).set_index("symbol")
show = ["BUB1"] + sac + mit + rep + hk
print(
    r.loc[show, ["log2FoldChange", "lfcSE", "pvalue", "padj"] + lines].to_string(
        float_format="%.4g"
    )
)
print("BH<0.05:", (results.padj < 0.05).sum())
for name, gs in panels.items():
    a = r.loc[gs, lines]
    print(
        name,
        "median LFC by line",
        a.median().values,
        "genes down in all lines",
        sum((a < 0).all(1)),
        "BH<0.05",
        sum(r.loc[gs, "padj"] < 0.05),
    )
