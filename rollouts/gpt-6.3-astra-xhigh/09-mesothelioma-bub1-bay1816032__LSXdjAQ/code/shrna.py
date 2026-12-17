from pathlib import Path
import json, pandas as pd, numpy as np, os, hashlib
from scipy.stats import rankdata

os.chdir("/app/analysis")
p = Path("raw")
ann = pd.read_csv(p / "shRNA-mapping.csv")
ann = ann.loc[~ann.duplicated("Barcode Sequence", keep=False)].set_index(
    "Barcode Sequence"
)["Gene Symbol"]
m = pd.read_csv(p / "sample_info.csv").set_index("CCLE_ID")
meso = m.index[m.disease.eq("mesothelioma")]
neg = pd.read_csv(p / "Hart-neg-controls.csv").Gene_Symbol
pos = pd.read_csv(p / "Hart-pos-controls.csv").Gene_Symbol
out = []
hair = []
rng = np.random.default_rng(123)
for item in json.loads((p / "sh_manifest.json").read_text()):
    if item["id"] not in [11489657, 11489699, 11489702, 11489705]:
        continue
    fn = item["name"]
    file = p / fn
    assert (
        hashlib.file_digest(file.open("rb"), "md5").hexdigest() == item["computed_md5"]
    )
    hdr = pd.read_csv(file, nrows=0)
    names = hdr.columns.intersection(meso)
    x = pd.read_csv(file, usecols=["Unnamed: 0"] + list(names), index_col=0)
    x = x.loc[x.index.intersection(ann.index)]
    assert x.index.is_unique
    gene = ann.loc[x.index]
    targ = gene == "BUB1"
    print(
        fn,
        "n hairpins, BUB1, neg, pos",
        len(x),
        targ.sum(),
        gene.isin(neg).sum(),
        gene.isin(pos).sum(),
        flush=True,
    )
    for label, idx in [
        ("BUB1", targ),
        ("nonessential", gene.isin(neg)),
        ("essential", gene.isin(pos)),
    ]:
        z = x.loc[idx].copy()
        z["gene"] = gene[idx]
        z["pool"] = fn
        z["label"] = label
        hair.append(z.reset_index())
    if not targ.sum():
        continue
    n = x.loc[gene.isin(neg)].median()
    e = x.loc[gene.isin(pos)].median()
    fc = x.loc[targ] - n
    print("BUB1 hairpin LFCs, centered on nonessential", fc.round(3).to_string())
    print("n/e medians", n.round(3).to_list(), e.round(3).to_list())
    for col in x:
        out.append(
            dict(
                pool=fn,
                model=col,
                n=fc[col].count(),
                median=fc[col].median(),
                neg=(fc[col] < 0).sum(),
                pos_med=e[col] - n[col],
            )
        )
H = pd.concat(hair, ignore_index=True)
H.to_csv("hairpins.tsv.gz", sep="\t", index=False)
table = pd.DataFrame(out)
print(table.round(3).to_string(index=False))
table.to_csv("shRNA_byPool.tsv", sep="\t", index=False)
for project, sel in [
    ("DRIVE", H.pool.str.startswith("drive")),
    ("Achilles", H.pool.str.startswith("achilles")),
]:
    t = H[sel].copy()
    keys = t.columns.intersection(meso)
    t.loc[:, keys] = (
        t[keys]
        - t[["pool"]].join(
            t[t.label == "nonessential"].groupby("pool")[keys].median(), on="pool"
        )[keys]
    )
    ident = next(k for k in ["Unnamed: 0", "index", "Barcode Sequence"] if k in t)
    cols = keys[t[keys].notna().any(axis=0)]
    t = t.groupby([ident, "gene", "label"])[cols].median().reset_index()
    print(project, "lines", list(cols))
    z = t[t.label == "BUB1"][cols]
    print(
        "targeting centered median, nneg, n",
        z.median().round(3).to_dict(),
        (z < 0).sum().to_dict(),
        z.count().to_dict(),
    )
    print("pooled neg/pos gene median for genes with >=3 hairpins")
    for label in ["nonessential", "essential"]:
        t1 = t[t.label == label].groupby("gene")[cols]
        v = t1.median().where(t1.count() >= 3).dropna(how="all").median(axis=1)
        print(
            label,
            len(v),
            np.percentile(v, [2.5, 50, 97.5]),
            sum(v <= z.median().median()),
            "vs",
            z.median().median(),
        )
