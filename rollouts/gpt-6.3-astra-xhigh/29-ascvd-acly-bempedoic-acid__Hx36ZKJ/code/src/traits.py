from harmonize import *

base = (
    "https://csg.sph.umich.edu/willer/public/glgc-lipids2021/results/ancestry_specific/"
)
traits = [
    "LDL_INV_AFR_HRC_1KGP3_others_ALL",
    "LDL_INV_EAS_1KGP3_ALL",
    "LDL_INV_SAS_HRC_1KGP3_others_ALL",
    "LDL_INV_HIS_1KGP3_ALL",
] + [t + "_INV_EUR_HRC_1KGP3_others_ALL" for t in ["TC", "HDL", "logTG"]]


def extra(t):
    tag = "_".join(t.split("_")[:3])
    f = R / (tag + ".txt.gz")
    if not f.exists():
        f.write_bytes(
            gzip.compress(
                b"\n".join(
                    tbi(
                        base + t + ".meta.singlevar.results.gz",
                        tag,
                        17,
                        39920000,
                        40100000,
                    )
                )
                + b"\n"
            )
        )


jobs(extra, traits, 4)
from scipy.stats import chi2

x = pd.read_table(O / "ACLY.tsv").query(
    'rs in ["rs13412","rs12952040","rs2304497","rs41283425"]'
)
a = []
for t in traits:
    tag = "_".join(t.split("_")[:3])
    if not (R / (tag + ".txt.gz")).exists():
        continue
    d = load(tag)
    for u in x.itertuples():
        for j in d[d.POS_b37 == u.b37].itertuples():
            if {j.REF, j.ALT} != {u.ref, u.alt}:
                continue
            fac = 1 if u.alt == j.ALT else -1
            a.append(
                [
                    tag,
                    u.rs,
                    u.alt,
                    j.N,
                    j.POOLED_ALT_AF if fac == 1 else 1 - j.POOLED_ALT_AF,
                    fac * j.EFFECT_SIZE,
                    j.SE,
                    j.pvalue,
                    j.pvalue_GC,
                ]
            )
a = pd.DataFrame(a, columns="dataset rs EA N AF beta se p pg".split())
print(a.to_string(index=False))
a.to_csv(O / "traits.tsv", sep="\t", index=False)
for rs, d in a[a.dataset.str.startswith("LDL")].groupby("rs"):
    d = d[d.AF.between(0.01, 0.99)]
    w = 1 / d.se**2
    mu = (d.beta * w).sum() / w.sum()
    se = w.sum() ** -0.5
    print(
        "non-EUR",
        rs,
        "k,beta,se,p,pHet",
        len(d),
        mu,
        se,
        2 * norm.sf(abs(mu / se)),
        chi2.sf((w * (d.beta - mu) ** 2).sum(), len(d) - 1),
    )
