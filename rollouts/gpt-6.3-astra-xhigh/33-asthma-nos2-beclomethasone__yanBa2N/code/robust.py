from common import *
from sklearn.model_selection import RepeatedKFold
from sklearn.linear_model import LinearRegression
from sklearn.metrics import mean_squared_error

# Sensitivity: honest folds for incremental association with FeNO, conditional on deposited preprocessing.
a = pd.read_table(out / "RNA201955.tsv").query("case == 1").dropna(subset="feno")
a = a.reset_index(drop=True)
a["Male"] = (a.sex == "Male").astype(int)
a["Smoker"] = (a.current_smok == "Y").astype(int)
pred = {k: [] for k in ["base", "NOS2", "NOS3"]}
for train, test in RepeatedKFold(n_splits=5, n_repeats=50, random_state=233).split(a):
    t = a.loc[train]
    z = (a[t2] - t[t2].mean()) / t[t2].std()
    X = a[["age", "Male", "Smoker", "step"]].assign(T2=z.mean(axis=1))
    for k in pred:
        mat = X if k == "base" else X.assign(extra=a[k])
        f = LinearRegression().fit(mat.loc[train], t.logFeNO)
        pred[k].extend(list(zip(test, f.predict(mat.loc[test]))))
for k, p in pred.items():
    v = np.array(p)
    y = a.logFeNO.values[v[:, 0].astype(int)]
    err = (v[:, 1] - y) ** 2
    print(
        k,
        "n",
        len(a),
        "RMSE log2",
        err.mean() ** 0.5,
        "R2 vs grand mean",
        1 - err.mean() / a.logFeNO.var(ddof=0),
        "range 50 repeats",
        np.quantile(np.sqrt(err.reshape(50, len(a)).mean(axis=1)), [0.1, 0.9]),
    )
for k in ["ABRIDGE", "CABFIR", "ROLD"]:
    b = a[a.site == k]
    print(k, len(b), st.spearmanr(b.feno, b.NOS2))
for k in [
    "Air67472",
    "RNA201955",
    "Bronch63142",
    "Count301357_BRUSHING",
    "Epithelial89809",
]:
    a = pd.read_table(out / (k + ".tsv"))
    a = a[a.case == 1]
    r = a[["T2"] + [x for x in nos if x in a]].corr("spearman").T2
    print(k, len(a), r.round(4).to_dict())
# Reporter controls. Only per-well concentration readouts, using exact dose in each assay.
for aid in [720693, 743040]:
    if (raw / f"AID{aid}.csv").exists():
        continue
    u = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/"
    s = get(u + "description/JSON").json()["PC_AssayContainer"][0]["assay"]["descr"]
    (raw / f"{aid}protocol.txt").write_text("\n".join(s["protocol"]))
    p = Path("/tmp/S" + str(aid) + ".csv")
    text = (
        p.read_text()
        if p.exists()
        else get(u + "CSV?cid=20469,21700,5743,6013,2519").text
    )
    z = []
    for row in list(csv.DictReader(io.StringIO(text)))[5:]:
        for k, v in row.items():
            m = re.fullmatch(r"Activity at ([.\d]+) uM-Replicate_(\d+)", k)
            if m and v:
                z.append(
                    [
                        row["PUBCHEM_CID"],
                        row["PUBCHEM_SID"],
                        float(m[1]) * 1000,
                        int(m[2]),
                        float(v),
                    ]
                )
    d = pd.DataFrame(z, columns=["cid", "sid", "nM", "rep", "signal"])
    d.to_csv(raw / f"AID{aid}.csv", index=False)
for aid in [720691, 720693, 743075, 743036, 743066, 743040]:
    d = pd.read_csv(raw / f"AID{aid}.csv")
    if "type" in d:
        d = d[~d.type.fillna("").str.startswith("W")]
    if "readout" in d:
        d = d[d.readout == "Ratio"]
    z = d[d.cid.isin([20469, 21700, 5743, 2519, 6013, 5757, 5819])]
    print(
        aid,
        z[z.nM.between(111, 165)]
        .groupby(["cid", "nM"])
        .signal.agg(["count", "median", "min", "max"])
        .round(3)
        .to_string(),
    )
    if aid == 720693:
        print(z[z.nM < 1000].groupby("cid").signal.agg(["min", "max"]))
