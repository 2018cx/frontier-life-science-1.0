from geo import *
import pandas as pd, numpy as np, scipy.stats as st, statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from functools import lru_cache

out = base / "tables"
fig = base / "figures"
genes = "NOS2 NOS1 NOS3 POSTN CLCA1 SERPINB2 PTPRC EPCAM KRT5 FOXJ1 SCGB1A1 MUC5AC CCL26 FKBP5 TSC22D3 DUSP1 CXCL8 CXCL10 IL6 TNF CXCL1 CXCL2 CCL2 IL1B NFKBIA IFIT1 OAS1 ISG15 GAPDH RPLP0 ACTB".split()
t2 = ["POSTN", "CLCA1", "SERPINB2"]
markers = ["PTPRC", "EPCAM", "KRT5", "FOXJ1", "SCGB1A1"]
nos = ["NOS2", "NOS1", "NOS3"]


def read(g, vals=False):
    files = sorted(raw.glob(f"GSE{g}*series_matrix*"))
    ms = []
    assert files, g
    for f in files:
        meta = {}
        with gzip.open(f, "rt", errors="ignore") as fp:
            for line in fp:
                if line.startswith("!series_matrix_table_begin"):
                    break
                if not line.startswith("!Sample_"):
                    continue
                key, *v = next(csv.reader([line], delimiter="\t"))
                key = key[8:].replace("_ch1", "")
                if key == "characteristics":
                    for l in set(z.split(": ", 1)[0] for z in v if ": " in z):
                        meta[l.lower()] = [
                            z.split(": ", 1)[-1] if z.startswith(l + ": ") else ""
                            for z in v
                        ]
                elif (
                    key
                    in [
                        "title",
                        "description",
                        "source_name",
                        "platform_id",
                        "geo_accession",
                        "supplementary_file",
                    ]
                    and key not in meta
                ):
                    meta[key] = v
            m = pd.DataFrame(meta).set_index("geo_accession")
            ms.append(m)
            if vals:
                x = pd.read_csv(
                    fp, index_col=0, sep="\t", comment="!", na_values=["null"]
                )
                assert x.columns.equals(m.index)
                return m, x
    return pd.concat(ms)


@lru_cache
def annot(n):
    f = raw / f"GPL{n}.annot.gz"
    q = pd.DataFrame(
        [
            v
            for v in (l.split("\t", 4)[:4] for l in gzip.open(f, "rt", errors="ignore"))
            if len(v) == 4 and v[2] in genes
        ],
        columns=["probe", "title", "symbol", "entrez"],
    )
    return q


def array(g):
    m, x = read(g, True)
    n = int(m.platform_id.iloc[0][3:])
    a = annot(570 if n in [16311, 10200] else n).copy()
    if n in [16311, 10200]:
        a["probe"] = a.entrez + "_at"
    a = a[a.probe.isin(x.index)].drop_duplicates("probe")
    a.to_csv(out / f"{g}_mapping.csv", index=False)
    expr = x.loc[a.probe]
    if g == 37058:
        expr = np.log2(expr)
    y = expr.groupby(a.set_index("probe").symbol).mean().T
    return m.join(y)


@lru_cache
def emap():
    a = pd.read_csv(
        raw / "GSE206510_Control_IL13_over_unst.txt.gz",
        sep="\t",
        usecols=["Identifier", "gene_name"],
        quoting=csv.QUOTE_NONE,
    )
    a = a[a.gene_name.isin(genes)]
    a.to_csv(out / "ensembl.csv", index=False)
    return a.set_index("Identifier").gene_name


def sel(x):
    ids = emap().index.intersection(x.index)
    return x.loc[ids].groupby(emap()).sum().T


def median_ratio(x):
    a = np.log(x.loc[(x > 0).all(axis=1)])
    sf = np.exp(a.sub(a.mean(axis=1), axis=0).median())
    return x / sf, sf


def score(d, g=t2):
    return ((d[g] - d[g].mean()) / d[g].std()).mean(axis=1, skipna=False)


def reg(d, y, x, adjust="", show=True):
    fit = smf.ols(f"{y} ~ {x} " + (" + " + adjust if adjust else ""), data=d).fit(
        cov_type="HC3", use_t=True
    )
    r = [int(fit.nobs), fit.params[x], *fit.conf_int().loc[x].tolist(), fit.pvalues[x]]
    if show:
        print(
            f"{y} ~ {x} {adjust}: n={r[0]}, {r[1]:.4f} [{r[2]:.4f},{r[3]:.4f}] P={r[4]:.4g}"
        )
    return r


def paired(z):
    z = np.asarray(z)
    ci = st.ttest_1samp(z, 0).confidence_interval()
    return [len(z), np.mean(z), *ci, st.wilcoxon(z).pvalue, (z > 0).sum()]


def save(d, tag):
    d.to_csv(out / (str(tag) + ".tsv"), sep="\t")
