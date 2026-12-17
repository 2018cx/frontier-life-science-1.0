from core import *

res = []
assoc = []
for series in [157103, 152418, 171110]:
    m = meta(series)
    if series == 157103:
        y = read("*157103*genes*")
        m.index = [
            ("NC" if t.startswith("NON") else "C") + str(int(t.split("_")[1]))
            for t in m.title
        ]
        m["case"] = (m["disease state"] == "COVID-19").astype(int)
        m["ICU"] = (m.icu == "yes").astype(int)
        m["vent"] = (m["mechanical ventilation"] == "yes").astype(int)
        m["age"] = pd.to_numeric(m["age (years)"], errors="coerce")
        m["male"] = m.Sex.map({"male": 1, "female": 0})
        m["cci"] = pd.to_numeric(m["charlson score"], errors="coerce")
        m["CRP"] = np.log2(pd.to_numeric(m["crp (mg/l)"], errors="coerce") + 1)
        m["ferritin"] = np.log2(
            pd.to_numeric(m["ferritin (ng/ml)"], errors="coerce") + 1
        )
        m["VFD"] = pd.to_numeric(m["ventilator-free days"], errors="coerce")
    if series == 152418:
        y = read("*152418*RawCounts*")
        m.index = m.title
        h = (
            pd.read_csv(
                raw / "hgnc_complete_set.txt",
                sep="\t",
                usecols=["symbol", "ensembl_gene_id"],
            )
            .dropna()
            .drop_duplicates("ensembl_gene_id", keep=False)
            .set_index("ensembl_gene_id")
            .symbol
        )
        y = y.rename(index=h.to_dict())
        m["case"] = (m["disease state"] == "COVID-19").astype(int)
        m["high"] = m.severity.isin(["Severe", "ICU"]).astype(int)
        m["male"] = (m.gender == "M").astype(int)
    if series == 171110:
        y = read("*171110*raw_counts*", skiprows=[1, 2])
        m.index = m.title.str.split().str[0]
        m["case"] = (m.status == "Severe Covid-19").astype(int)
    assert m.index.is_unique and set(m.index) == set(y.columns), (
        m.index.difference(y.columns),
        y.columns.difference(m.index),
    )
    if series == 152418:
        m = m.loc[~m.title.str.startswith(("S145_", "S175_", "S177_"))]
    y = y.loc[:, m.index]
    s = scores(normalize(y))
    print(
        series,
        "group counts",
        m.case.value_counts().to_dict(),
        "absent",
        list(s.columns[s.isna().all()]),
        "PARP1 min count",
        y.loc["PARP1"].min(),
    )
    s.join(m).to_csv(out / f"{series}_samples.tsv", sep="\t")
    case = m.case == 1
    if series == 157103:
        print("ICU", pd.crosstab(m.case, m.ICU), "vent", pd.crosstab(m.case, m.vent))
        print(
            "clinical missing",
            m.loc[case, ["age", "male", "cci", "CRP", "ferritin", "VFD"]]
            .isna()
            .sum()
            .to_dict(),
        )
    bc = (
        ["age", "male", "cci"]
        if series == 157103
        else (["male"] if series == 152418 else [])
    )
    comp = ["Neut", "Mono", "Tcell", "Bcell", "NK"]
    for name, idx, exp, extra in [("case", m.index, m.case, [])] + (
        [
            ("ICU", m.index[case], m.ICU, []),
            ("vent", m.index[case], m.vent, []),
            ("ICUneg", m.index[~case], m.ICU, []),
            ("interaction", m.index, m.case * m.ICU, ["ICU", "case"]),
            ("caseICUadj", m.index, m.case, ["ICU"]),
        ]
        if series == 157103
        else ([("high", m.index[case], m.high, [])] if series == 152418 else [])
    ):
        for mod, cov in {
            "crude": [],
            "clinical": bc,
            "mix": bc + comp,
            "mixcycle": bc + comp + ["Cycle"],
        }.items():
            if mod == "clinical" and not bc:
                continue
            for g in endpoints:
                if g in cov:
                    continue
                z = fit(s.loc[idx, g], exp.loc[idx], m.join(s).loc[idx, cov + extra])
                res.append(dict(series=series, test=name, model=mod, g=g, **z))
    if series == 157103:
        d = m.join(s).loc[case]
        for mod, cov in {
            "crude": [],
            "clinical": bc + ["ICU"],
            "mix": bc + ["ICU"] + comp,
            "mixcycle": bc + ["ICU"] + comp + ["Cycle"],
        }.items():
            for x in ["PARP1", "IFN_PARPs", "AIFM1", "MIF", "Caspase", "Ref"]:
                for g in [
                    "IFN",
                    "Inflam",
                    "CRP",
                    "ferritin",
                    "VFD",
                    "AIFM1",
                    "MIF",
                    "Caspase",
                    "IFN_PARPs",
                ]:
                    if x == g:
                        continue
                    sub = d[[x, g] + cov].dropna()
                    arr = sub.rank()
                    design = sm.add_constant(arr[cov])
                    a = sm.OLS(arr[x], design).fit().resid
                    b = sm.OLS(arr[g], design).fit().resid
                    r = stats.pearsonr(a, b).statistic
                    df = len(sub) - len(cov) - 2
                    p = 2 * stats.t.sf(abs(r) * np.sqrt(df / (1 - r * r)), df)
                    assoc.append(dict(model=mod, x=x, g=g, n=len(sub), r=r, p=p))
res = pd.DataFrame(res)
res["q"] = res.groupby(["series", "test", "model"]).p.transform(bh)
res.to_csv(out / "blood.tsv", index=False, sep="\t")
assoc = pd.DataFrame(assoc)
assoc["q"] = assoc.groupby(["x", "model"]).p.transform(bh)
assoc.to_csv(out / "correlation.tsv", sep="\t", index=False)
print(res.query('g=="PARP1" and model!="mixcycle"').round(4).to_string(index=False))
print(
    res.query(
        'test in ["case","ICU","vent","high"] and model in ["clinical","mix"] and g in ["IFN","Inflam","IFN_PARPs","Caspase","AIFM1","MIF"] and series==157103'
    )
    .round(4)
    .to_string(index=False)
)
print(assoc.query('x=="PARP1"').round(5).to_string(index=False))
