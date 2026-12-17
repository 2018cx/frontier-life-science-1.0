from core import *
from collections import Counter

y = read("mouse_archs*")
print(y.shape, "unique count profiles", len({k.tobytes() for k in y.values.T}))
assert (y[meta(147955).gsm].values == y[meta(147957).gsm].values).all()
print("GSE147955 vs 147957 all 16 vectors identical")
mods = {
    "IFNg": "Stat1 Irf1 Cxcl9 Cxcl10 Gbp2 Socs1 Tap1 Psmb9",
    "IFN": "Isg15 Mx1 Oas1a Ifit1 Ifit3 Ddx58 Ifih1",
    "Inflam": "Il1b Il6 Tnf Cxcl1 Ccl2 Nfkbia Tnfaip3",
    "IFN_PARPs": "Parp9 Parp12 Parp14",
    "Ref": "Tbp Ppia Rplp0",
}
res = []
samples = []
for series, label in [(147956, "KO"), (147958, "KD"), (147955, "PJ34")]:
    m = meta(series).set_index("gsm")
    z = y[m.index]
    print(label, "excluded <1M", z.sum()[z.sum() < 1e6].to_dict())
    m = m[z.sum() >= 1e6].copy()
    m["treated"] = m.title.str.contains("Ko|Parp1|PJ34").astype(int)
    m["time"] = m.title.str.extract(r"_(\d)h")[0].fillna("0").astype(int)
    print(m.groupby(["treated", "time"]).size().to_dict())
    x = normalize(z[m.index])
    genes = list(
        dict.fromkeys(
            "Parp1 Parp2 Parg Aifm1 Mif Casp3".split()
            + sum([s.split() for s in mods.values()], [])
        )
    )
    s = x[genes].copy()
    for k, gs in mods.items():
        s[k] = s[gs.split()].mean(axis=1)
    samples.append(m.join(s))
    for g in s.columns:
        for t in sorted(m.time.unique()):
            b = s.loc[(m.time == t) & (m.treated == 0), g]
            a = s.loc[(m.time == t) & (m.treated == 1), g]
            bc = s.loc[(m.time == 0) & (m.treated == 0), g]
            ac = s.loc[(m.time == 0) & (m.treated == 1), g]
            delta = (a.mean() - ac.mean()) - (b.mean() - bc.mean())
            row = dict(
                arm=label,
                t=t,
                g=g,
                ctrl=b.mean(),
                pert=a.mean(),
                stim_ctrl=b.mean() - bc.mean(),
                stim_pert=a.mean() - ac.mean(),
                interaction=delta,
                **wel(a, b),
            )
            if t and min(len(a), len(b), len(ac), len(bc)) >= 2:
                v = np.array([i.var() / len(i) for i in [a, b, bc, ac]])
                se = v.sum() ** 0.5
                df = v.sum() ** 2 / (v @ v) if se > 0 else np.nan
                row.update(
                    dlo=delta - stats.t.ppf(0.975, df) * se,
                    dhi=delta + stats.t.ppf(0.975, df) * se,
                    dp=2 * stats.t.sf(abs(delta) / se, df) if se else np.nan,
                )
            res.append(row)
r = pd.DataFrame(res)
r["q"] = r.groupby(["arm", "t"]).p.transform(bh)
r["dq"] = r.groupby(["arm", "t"]).dp.transform(bh)
r.to_csv(out / "perturb.tsv", sep="\t", index=False)
print(
    r.query(
        't==2 and g in ["Parp1","IFNg","IFN","Inflam","IFN_PARPs","Cxcl10","Irf1","Stat1","Ref","Aifm1","Mif"]'
    )[
        [
            "arm",
            "g",
            "n0",
            "n1",
            "b",
            "lo",
            "hi",
            "q",
            "stim_ctrl",
            "stim_pert",
            "interaction",
            "dlo",
            "dhi",
            "dq",
        ]
    ]
    .round(3)
    .to_string(index=False)
)
print(
    r.query('t!=2 and g in ["Parp1","IFNg","IFN","Inflam","Cxcl10","Ref"]')[
        ["arm", "t", "g", "b", "stim_ctrl", "stim_pert", "interaction", "dq"]
    ]
    .round(3)
    .to_string(index=False)
)
pd.concat(samples).to_csv(out / "perturb_samples.tsv", sep="\t")
