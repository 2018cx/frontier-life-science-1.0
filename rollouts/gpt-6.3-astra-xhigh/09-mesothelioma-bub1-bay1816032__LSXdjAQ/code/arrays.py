import gzip
from panels import *
from pathlib import Path
import os, numpy as np, pandas as pd
from scipy import stats

os.chdir("/app/analysis")
ls = Path("raw/array_labels.txt").read_text().splitlines()
tags = lambda s: [l.split(" = ")[1] for l in ls if l.startswith(s + " = ")]
ids = tags("^SAMPLE")
assert set(tags("!Sample_label_ch1")) == {"Cy5"} and set(tags("!Sample_label_ch2")) == {
    "Cy3"
}
print(
    "ch1/2", set(tags("!Sample_source_name_ch1")), set(tags("!Sample_source_name_ch2"))
)
res = []
allgenes = {}
gs = ["BUB1"] + sac + mit + rep + hk
for i, name, gpl in zip(ids, tags("!Sample_title"), tags("!Sample_platform_id")):
    path = Path("raw/" + i + ".txt.gz")
    assert path.exists(), path
    cols = [
        "GeneName",
        "ProbeName",
        "SystematicName",
        "ControlType",
        "rProcessedSignal",
        "gProcessedSignal",
        "rIsWellAboveBG",
        "gIsWellAboveBG",
        "rIsSaturated",
        "gIsSaturated",
        "rIsFeatNonUnifOL",
        "gIsFeatNonUnifOL",
        "rMedianSignal",
        "gMedianSignal",
        "rBGMedianSignal",
        "gBGMedianSignal",
    ]
    a = pd.read_csv(
        path,
        sep="\t",
        skiprows=next(
            ii
            for ii, ll in enumerate(gzip.open(path, "rt"))
            if ll.startswith("FEATURES")
        ),
        usecols=cols,
        low_memory=False,
    )
    a = a[a.ControlType.eq(0)]
    sel = a.ProbeName.eq("A_23_P124417")
    assert sel.sum() == 1
    good = (
        (a.rIsWellAboveBG == 1)
        & (a.gIsWellAboveBG == 1)
        & (a.rIsSaturated == 0)
        & (a.gIsSaturated == 0)
        & (a.rIsFeatNonUnifOL == 0)
        & (a.gIsFeatNonUnifOL == 0)
    )
    v = a.loc[sel].iloc[0]
    a = a.copy()
    a["M"] = np.log2(a.rProcessedSignal / a.gProcessedSignal)
    raw = np.log2(
        ((a.rMedianSignal - a.rBGMedianSignal).clip(lower=0) + 50)
        / ((a.gMedianSignal - a.gBGMedianSignal).clip(lower=0) + 50)
    )
    raw -= raw[good].median()
    a["GeneName"] = a.GeneName.replace(
        {"CDC2": "CDK1", "BUBR1": "BUB1B", "STK6": "AURKA", "STK12": "AURKB"}
    )
    g = a[good].groupby(["GeneName", "ProbeName"]).M.median().groupby(level=0).median()
    allgenes[i] = g
    rec = dict(
        sample=i,
        line=name.split(", ")[-1],
        GPL=gpl,
        probe=v.ProbeName,
        symbol=v.GeneName,
        refseq=v.SystematicName,
        passed=bool(good[sel].iloc[0]),
        red=v.rProcessedSignal,
        green=v.gProcessedSignal,
        BUB1=a.M[sel].iat[0],
        raw=raw[sel].iat[0],
        background=g.median(),
    )
    rec.update({n: g.reindex(panel).median() for n, panel in panels.items()})
    res.append(rec)
x = pd.DataFrame(res)
x.to_csv("array.tsv", sep="\t", index=False)
pd.DataFrame(allgenes).to_csv("array_genes.tsv", sep="\t")
print(x.round(3).to_string(index=False))
print(
    "ALL signals BUB1>0, passed, median log2, fold",
    sum(x.BUB1 > 0),
    x.passed.sum(),
    x.BUB1.median(),
    2 ** x.BUB1.median(),
)
z = x.loc[x.passed].copy()
print(
    "passed n",
    len(z),
    "median log2, fold, positives, sign p (conditional on ref)",
    z.BUB1.median(),
    2 ** z.BUB1.median(),
    sum(z.BUB1 > 0),
    stats.binomtest(sum(z.BUB1 > 0), len(z)).pvalue,
)
print(
    "raw background-adjusted normalized >0, median, rho",
    sum(z.raw > 0),
    z.raw.median(),
    stats.spearmanr(z.BUB1, z.raw),
)
print(z.groupby("GPL").BUB1.agg(["size", "median"]))
print("median and correlation with BUB1")
for n in list(panels) + ["background"]:
    print(
        n,
        z[n].median(),
        stats.spearmanr(z.BUB1, z[n], nan_policy="omit"),
        "BUB1 minus median panel",
        np.median(z.BUB1 - z[n]),
    )
