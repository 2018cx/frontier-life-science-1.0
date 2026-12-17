import numpy as np, pandas as pd, os, csv, gzip, re, itertools
from pathlib import Path
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm

os.chdir(Path(__file__).resolve().parent)
raw = Path("raw")
out = Path("results")
modules = {
    k: v.split()
    for k, v in {
        "IFN": "ISG15 MX1 OAS1 IFIT1 IFIT3 DDX58 IFIH1",
        "Inflam": "IL1B IL6 TNF CXCL8 CCL2 NFKBIA TNFAIP3",
        "IFN_PARPs": "PARP9 PARP12 PARP14",
        "Caspase": "CASP3 CASP7 CASP8 CASP9 BAX BAK1",
        "Cycle": "MKI67 TOP2A PCNA MCM2",
        "Neut": "FCGR3B CEACAM8 CSF3R CXCR2",
        "Mono": "LST1 CTSS FCN1 CD14",
        "Tcell": "CD3D CD3E TRAC CD2",
        "Bcell": "MS4A1 CD79A CD19",
        "NK": "GNLY KLRD1 NKG7",
        "Ref": "RPLP0 TBP PPIA",
    }.items()
}
endpoints = "PARP1 PARP2 HPF1 PARG ADPRS AIFM1 MIF IFN Inflam IFN_PARPs Caspase Cycle Ref".split()
alias = {"RIGI": "DDX58", "C4orf27": "HPF1", "ADPRHL2": "ADPRS", "IL8": "CXCL8"}


def read(pattern, **kw):
    return pd.read_csv(next(raw.glob(pattern)), sep="\t", index_col=0, **kw)


def meta(series):
    rows = [
        a
        for a in csv.reader(
            gzip.open(next(raw.glob("GSE" + str(series) + "*matrix*gz")), "rt"),
            delimiter="\t",
        )
        if a
        and a[0]
        in ["!Sample_title", "!Sample_geo_accession", "!Sample_characteristics_ch1"]
    ]
    return pd.DataFrame(
        [
            dict(
                title=a[0],
                gsm=a[1],
                **{
                    b.split(": ", 1)[0]: b.split(": ", 1)[1] for b in a[2:] if ": " in b
                },
            )
            for a in list(zip(*rows))[1:]
        ]
    )


def normalize(y):
    y = y.rename(index=alias).groupby(level=0, sort=False).sum()
    assert (y.values >= 0).all()
    nonzero = y.loc[y.min(axis=1) > 0]
    lognz = np.log(nonzero)
    size = np.exp(lognz.sub(lognz.mean(axis=1), axis=0).median(axis=0))
    return np.log2(y.div(size, axis=1) + 1).T


def scores(z):
    frame = z.reindex(
        columns=list(dict.fromkeys(endpoints + sum(modules.values(), [])))
    )
    for k, genes in modules.items():
        frame[k] = frame[genes].mean(axis=1)
    return frame


def bh(x):
    x = x.copy()
    ok = x.notna()
    x[ok] = multipletests(x[ok], method="fdr_bh")[1]
    return x


def fit(y, x, cov=None):
    mat = (
        pd.concat(
            [
                y.rename("y"),
                x.rename("x"),
                pd.DataFrame(index=x.index) if cov is None else cov,
            ],
            axis=1,
        )
        .dropna()
        .astype(float)
    )
    m = sm.OLS(mat.y, sm.add_constant(mat.drop(columns="y"))).fit(
        cov_type="HC3", use_t=True
    )
    return dict(
        n=len(mat),
        b=m.params.x,
        lo=m.conf_int().loc["x", 0],
        hi=m.conf_int().loc["x", 1],
        p=m.pvalues.x,
    )


def wel(a, b):
    a = np.array(a, float)
    b = np.array(b, float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    if min(len(a), len(b)) < 2 or a.var() + b.var() == 0:
        return dict(
            n1=len(a),
            n0=len(b),
            b=a.mean() - b.mean() if len(a) * len(b) else np.nan,
            lo=np.nan,
            hi=np.nan,
            p=np.nan,
        )
    t = stats.ttest_ind(a, b, equal_var=False)
    ci = t.confidence_interval()
    return dict(
        n1=len(a), n0=len(b), b=a.mean() - b.mean(), lo=ci.low, hi=ci.high, p=t.pvalue
    )
