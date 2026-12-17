from core import *

y = read("*147507*Human*")
assert set(y.columns) == set(meta(147507).title)
res = []
samp = []
rng = np.random.default_rng(14431)
obs = []
perm = []
feats = endpoints + ["ISG15", "IL6", "PARP14", "PARP9", "PARP12"]
for j in [1, 2, 5, 6, 7, 16, 9, 8]:
    z = y.filter(regex="^Series" + str(j) + "_")
    s = scores(normalize(z))
    samp.append(s)
    mock = s.filter(regex="_Mock_", axis=0)
    if j not in [9, 8]:
        treats = ["SARS-CoV-2_\\d$"]
    elif j == 9:
        treats = ["IFNB_12h", "IAV_"]
    else:
        treats = ["RSV_", "HPIV3_"]
    if j == 16:
        treats += ["Rux_"]
    for k in treats:
        a = s.filter(regex=k, axis=0)
        b = mock if k != "Rux_" else s.filter(regex="SARS-CoV-2_\\d$", axis=0)
        lab = "S" + str(j) + "_" + k.split("_")[0]
        print(
            lab,
            "n",
            len(a),
            len(b),
            "counts/lib (M)",
            np.round(z.sum().values / 1e6, 2),
            "missing/zero",
            list(s[feats].columns[(s[feats].max().fillna(0) == 0)]),
        )
        for g in feats:
            res.append(dict(group=lab, g=g, **wel(a[g], b[g])))
        if "SARS" in k:
            assert len(a) == len(b) == 3
            d = pd.concat([a, b])[feats].to_numpy()
            d[:, np.max(d, axis=0) == 0] = np.nan
            choices = np.array(
                [
                    np.mean(d[list(i)], axis=0)
                    - np.mean(d[list(set(range(6)) - set(i))], axis=0)
                    for i in itertools.combinations(range(6), 3)
                ]
            )
            obs.append(choices[0])
            perm.append(choices)
pd.concat(samp).to_csv(out / "cell_samples.tsv", sep="\t")
r = pd.DataFrame(res)
r["q"] = r.groupby("group").p.transform(bh)
r.to_csv(out / "cell.tsv", sep="\t", index=False)
o = np.array(obs)
draws = np.zeros((200000, len(feats)))
ns = np.sum(np.isfinite(o), axis=0)
for p in perm:
    draws += np.nan_to_num(p[rng.integers(20, size=len(draws))])
total = np.nansum(o, axis=0)
pv = ((np.abs(draws) >= np.abs(total) - 1e-10).sum(axis=0) + 1) / (len(draws) + 1)
pv[ns == 0] = np.nan
summary = pd.DataFrame(
    dict(g=feats, n=ns, b=total / np.maximum(ns, 1), p=pv, positive=(o > 0).sum(axis=0))
)
summary["q"] = bh(summary.p)
summary.to_csv(out / "cell_permutation.tsv", sep="\t", index=False)
print(summary.to_string(index=False))
print(
    r.pivot(index="group", columns="g", values="b")[
        [
            "PARP1",
            "PARP2",
            "PARG",
            "AIFM1",
            "MIF",
            "IFN",
            "Inflam",
            "IFN_PARPs",
            "Caspase",
            "Ref",
        ]
    ].round(3)
)
print(
    r.query('g=="PARP1" or (group=="S16_Rux" and g in ["IFN","Inflam","IFN_PARPs"])')
    .round(5)
    .to_string(index=False)
)
