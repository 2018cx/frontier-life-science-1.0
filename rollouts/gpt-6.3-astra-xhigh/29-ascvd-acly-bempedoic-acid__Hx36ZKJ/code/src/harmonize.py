from controls import *
import pandas as pd, numpy as np
from scipy.stats import norm
from scipy.special import logsumexp
from scipy.special import softmax


def load(t, g="ACLY"):
    return pd.read_table(
        R / (("" if g == "ACLY" else g) + t + ".txt.gz"),
        names=open(R / (t + ".header")).readline().strip().split("\t"),
        low_memory=False,
    )


def lift(c, p):
    v = lo.convert_coordinate("chr" + str(c), int(p) - 1)
    return (
        v[0][1] + 1
        if len(v) == 1 and v[0][2] == "+" and v[0][0] == "chr" + str(c)
        else -1
    )


def bial(a):
    return (
        a[a.ref.isin(list("ACGT")) & a.alt.isin(list("ACGT")) & a.ref.ne(a.alt)]
        .drop_duplicates("pos", keep=False)
        .copy()
    )


def joint(g):
    ch, s, e = regions[g]
    x = load("ldl", g)
    x.columns = "rs chrom b37 ref alt N studies af x sx lp px lg pg".split()
    x["pos"] = x.b37.map(lambda p: lift(ch, p))
    x = bial(x)
    x = x[
        (x.N >= 800000) & (x.af.between(0.01, 0.99)) & (x.sx > 0) & (x.pos > 0)
    ].copy()
    x["pal"] = (x.ref + x.alt).isin(["AT", "TA", "GC", "CG"])
    x["z"] = x.x / x.sx
    x["dist"] = np.maximum(0, np.maximum(s - x.b37, x.b37 - e))
    for t, y in [("nf", "n"), ("cad", "c"), ("fin", "f")]:
        a = load(t, g)
        if t == "nf":
            a = a.rename(
                columns={
                    "REF": "ref",
                    "ALT": "alt",
                    "POOLED_ALT_AF": "af",
                    "EFFECT_SIZE": "beta",
                    "SE": "se",
                    "pvalue": "p",
                }
            )
            a["pos"] = a.POS_b37.map(lambda p: lift(ch, p))
        if t == "cad":
            a = a.rename(
                columns={
                    "other_allele": "ref",
                    "effect_allele": "alt",
                    "base_pair_location": "pos",
                    "effect_allele_frequency": "af",
                    "p_value": "p",
                    "standard_error": "se",
                    "n": "ntot",
                }
            )
        if t == "fin":
            a = a.rename(columns={"af_alt": "af", "pval": "p", "sebeta": "se"})
        fields = ["ref", "alt", "beta", "se", "p", "af"] + (
            ["cases", "ntot", "markername"] if t == "cad" else []
        )
        a = bial(a).set_index("pos")[fields].reindex(x.pos).set_axis(x.index)
        flip = (a.alt == x.ref) & (a.ref == x.alt)
        same = (a.alt == x.alt) & (a.ref == x.ref)
        a.loc[flip, "beta"] *= -1
        a.loc[flip, "af"] = 1 - a.loc[flip, "af"]
        ok = (
            (flip | same)
            & (a.se > 0)
            & ((a.af - x.af).abs() < (0.2 if t == "fin" else 0.1))
        )
        if t == "cad":
            marker = pd.to_numeric(
                a.markername.str.extract(":(\\d+)_")[0], errors="coerce"
            )
            print(
                g,
                t,
                "align",
                sum(same),
                sum(flip),
                "pass",
                sum(ok),
                "b37 check",
                sum(ok & (marker == x.b37)),
                "af median diff",
                round((a.af - x.af).abs()[ok].median(), 5),
            )
            x["cases"] = a.cases[ok]
            x["ntot"] = a.ntot[ok]
        for col, key in zip(["beta", "se", "p", "af"], [y, "s" + y, "p" + y, "af" + y]):
            x[key] = a[col][ok]
    x.to_csv(O / (g + ".tsv"), sep="\t", index=False)
    return x


if __name__ == "__main__":
    for g in regions:
        x = joint(g)
        q = x.query("dist<=100000 and not pal").copy()
        q["Z2"] = q.z**2
        print(
            g,
            "counts all,nonpal,matchedCAD,Fin:",
            len(x.query("dist<=100000")),
            len(q),
            q.c.count(),
            q.f.count(),
        )
        print(
            pd.concat(
                [
                    q.nlargest(1, "Z2"),
                    q[q.dist == 0].nlargest(1, "Z2"),
                    q.nsmallest(1, "pc"),
                ]
            )
            .drop_duplicates("rs")[
                [
                    "rs",
                    "b37",
                    "pos",
                    "dist",
                    "ref",
                    "alt",
                    "af",
                    "N",
                    "x",
                    "sx",
                    "px",
                    "pg",
                    "Z2",
                    "c",
                    "sc",
                    "pc",
                    "cases",
                    "ntot",
                    "n",
                    "sn",
                    "f",
                    "sf",
                    "pf",
                ]
            ]
            .to_string(index=False)
        )
