from get import *
import pandas as pd, numpy as np, itertools
from scipy.stats import ttest_1samp, t

# Map ids by matching gene names in the annotation columns of GSE253091
ana = (
    pd.read_table(R / "253091.txt.gz", usecols=["gene_name", "gene_id"])
    .drop_duplicates("gene_name", keep=False)
    .set_index("gene_id")
    .gene_name.to_dict()
)
sterol = "HMGCS1 HMGCR MVK MVD IDI1 FDPS FDFT1 SQLE LSS DHCR7 DHCR24".split()
hk = "TBP ACTB GAPDH RPLP0".split()
panel = ["ACLY", "LDLR", "ACSS2", "SREBF2", "PCSK9"] + sterol + hk
D = []
for tiss in ["casmc", "pasmc"]:
    m = pd.read_csv(R / (tiss + ".gz"), index_col=0).rename(index=ana)
    print(tiss, m.shape, m.columns.to_list())
    print("missing", set(panel) - set(m.index))
    kd = m.filter(regex="_siACLY_")
    ctrl = m.filter(regex="_siSCR_")
    assert [j.replace("_siACLY_", "_siSCR_") for j in kd] == list(ctrl)
    d = pd.DataFrame(np.log2(kd.values + 1) - np.log2(ctrl.values + 1), index=m.index)
    d = d.loc[m.mean(1) >= 10]
    print("expressed", len(d), "all logFC median", d.mean(1).median())
    z = d.reindex(panel)
    z.loc["sterol.mean"] = d.reindex(sterol).mean(0)
    z.loc["controls.mean"] = d.reindex(hk).mean(0)
    D.append(z)
    print("sterol genes >=10", d.reindex(sterol).dropna().index.to_list())
    print(
        "raw normalized LDLR counts",
        kd.loc["LDLR"].to_list(),
        ctrl.loc["LDLR"].to_list(),
    )
    print("rank of ACLY by decrease", d.mean(1).rank().loc["ACLY"])
    z.to_csv(O / (tiss + ".tsv"), sep="\t")
for a, b in zip(
    ["coronary", "pulmonary", "pooled exploratory"],
    [D[0], D[1], pd.concat(D, axis=1, ignore_index=True)],
):
    print(a)
    out = []
    for s, y in b.iterrows():
        v = y.dropna().values
        k = len(v)
        if k < 3:
            continue
        l = v.mean()
        delta = t.ppf(0.975, k - 1) * v.std(ddof=1) / np.sqrt(k)
        p = ttest_1samp(v, 0).pvalue
        perm = np.abs(np.array(list(itertools.product([-1, 1], repeat=k))) @ v / k)
        out.append(
            [
                s,
                k,
                l,
                2**l,
                l - delta,
                l + delta,
                p,
                np.mean(perm >= abs(l) - 1e-10),
                sum(v > 0),
            ]
        )
    print(
        pd.DataFrame(
            out, columns="gene k logFC fold low high tP exact_signflip_P nplus".split()
        )
        .round(5)
        .to_string(index=False)
    )
