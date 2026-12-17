from common import *
import itertools

match = (
    pd.read_csv(raw / "Model.csv")[["ModelID", "CCLEName"]]
    .dropna()
    .set_index("CCLEName")
    .ModelID.to_dict()
)
mp = pd.read_csv(raw / "shRNA-mapping.csv").drop_duplicates()
mp = mp[~mp["Barcode Sequence"].duplicated(False)].set_index("Barcode Sequence")[
    "Gene Symbol"
]
rows = []
rng = np.random.default_rng(1956)
for lib in ["98k", "55k-batch2"]:
    x = pd.read_csv(
        raw / f"achilles-{lib}-repcollapsed-lfc.csv",
        index_col=0,
        usecols=lambda c: c == "Unnamed: 0" or match.get(c) in m.index,
    ).rename(columns=match)
    print(lib, x.shape)
    x = x.loc[x.index.intersection(mp.index)]
    x = x[x.columns.intersection(m[m.primary | m.mut].index)]
    G = mp.reindex(x.index)
    y = x.loc[G == "EGFR"]
    print("EGFR shRNAs", len(y), "unique 2:8mer", y.index.str[1:8].nunique())
    q = x.rank(pct=True)
    s = q.loc[y.index]
    w = m.loc[s.columns]
    wt = w[w.primary & ~w.mut].index
    mut = w[w.primary & w.mut].index
    print("median percentile and every percentile per hairpin, lowest = strongest")
    print(
        pd.concat(
            [w[["CellLineName", "group", "primary"]], s.median().rename("median"), s.T],
            axis=1,
        )
        .sort_values("median")
        .head(9)
        .round(3)
        .to_string()
    )
    print("other carriers", s.loc[:, w.mut].T.round(3).to_string())
    for metric, mat in [("percentile", s), ("raw", y)]:
        A = mat.median()
        print(metric, "median", compare(A[mut], A[wt]))
        print(metric, "mean", compare(mat[mut].mean(), mat[wt].mean()))
        if metric == "percentile":
            T = A[mut].mean()
            H = A[wt.union(mut)].to_numpy()
            null = np.array([np.mean(b) for b in itertools.combinations(H, len(mut))])
            print("exact per batch", len(null), T, (null <= T).mean())
            for i in mut:
                print(
                    i,
                    "rank",
                    int((A[wt] <= A[i]).sum() + 1),
                    "of",
                    len(wt) + 1,
                    "below shRNA WT medians",
                    sum(mat[i] < mat[wt].median(axis=1)),
                    "of",
                    len(mat),
                )
            tests = pd.DataFrame({"value": null, "prob": 1 / len(null)})
            rows.append((T, null, len(mut)))
    y.T.join(w).to_csv(tab / f"rnai_{lib}.csv")
    s.T.assign(median=s.median()).join(w).to_csv(tab / f"rnai_pct_{lib}.csv")
    if len(mut):
        print(
            "hairpin medians",
            pd.DataFrame({"wt": s[wt].median(axis=1), "mut": s[mut].median(axis=1)})
            .round(3)
            .to_string(),
        )
        d = q.groupby(G).median()
        d = d[G.value_counts().reindex(d.index) >= 3]
        effect = d[mut].mean(axis=1) - d[wt].mean(axis=1)
        print(
            "gene rank",
            effect.rank().loc["EGFR"],
            len(effect),
            "EGFR effect",
            effect.EGFR,
        )
obs = sum(a * k for a, b, k in rows)
null = sum(
    b.reshape([-1 if j == i else 1 for j in range(len(rows))]) * k
    for i, (a, b, k) in enumerate(rows)
)
print(
    "stratified sum",
    obs,
    len(null.ravel()),
    "one-sided p",
    (null <= obs + 1e-12).mean(),
    "doubled",
    2 * (null <= obs + 1e-12).mean(),
)
