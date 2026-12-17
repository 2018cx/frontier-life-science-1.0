from common import *
from sklearn.metrics import roc_auc_score

# Compute contrasts within study, never pool unlike scales.
contrasts = []


def contrast(name, d, adj="", group="case"):
    d = d.copy()
    d["T2"] = score(d)
    print(
        "\n",
        name,
        "counts",
        d[group].value_counts().to_dict(),
        "means",
        d.groupby(group).NOS2.mean().round(3).to_dict(),
        "AUC",
        round(roc_auc_score(d[group], d.NOS2), 3),
    )
    for y in nos + ["T2"]:
        if y in d:
            r = reg(d, y, group, adj)
            contrasts.append([name, y, group, adj, *r])
    if group == "case":
        for ext in [" + ".join(markers), "T2"]:
            if not all(z in d for z in ext.split(" + ")):
                continue
            a = " + ".join(filter(None, [adj, ext]))
            r = reg(d, "NOS2", group, a)
            contrasts.append([name, "NOS2", group, a, *r])
        cases = d[d.case == 1]
        print(
            "T2 Spearman in asthma",
            len(cases),
            st.spearmanr(cases.T2, cases.NOS2, nan_policy="omit"),
        )
    save(d, name)


# Clinical correlations
m = read(201955)
x = pd.read_csv(
    raw / "GSE201955_RNAseq_118_processeddata.txt.gz", index_col=0, sep="\t"
).T
assert set(m.description) == set(x.index) and m.description.is_unique
d = m.join(x[x.columns.intersection(genes)], on="description")
d["case"] = (d.asthma == "Asthma").astype(int)
d["T2"] = score(d)
outcomes = ["feno", "bal_eo", "blood_eo_abs", "bal_neut", "fev1_pct", "step", "ige"]
for v in outcomes + ["age", "bmi", "ancestry_pc1", "ancestry_pc2", "ancestry_pc3"]:
    d[v] = pd.to_numeric(d[v], errors="coerce")
d["logFeNO"] = np.log2(d.feno)
d["site"] = d["recruitment source"]
print(
    "201955",
    d.groupby("asthma")[["NOS2", "feno", "step"]].agg(["mean", "median", "count"]),
)
print(pd.crosstab(d.site, d.asthma))
print("available:", x.shape, x.columns.intersection(nos))
contrast("RNA201955", d)
adj = "age + C(sex) + C(current_smok) + C(batch) + ancestry_pc1 + ancestry_pc2 + ancestry_pc3"
reg(d, "NOS2", "case", adj)
a = d[d.case == 1].copy()
print("Spearman within asthma")
rng = np.random.default_rng(812)
rs = []
for v in outcomes:
    b = a[["NOS2", v]].dropna()
    r, p = st.spearmanr(b.NOS2, b[v])
    q = b.values[rng.integers(0, len(b), (5000, len(b)))]
    z = st.rankdata(q, axis=1)
    z = z - z.mean(axis=1, keepdims=True)
    cor = (z[:, :, 0] * z[:, :, 1]).sum(axis=1) / np.sqrt(
        (z**2).sum(axis=1).prod(axis=1)
    )
    rs.append([v, len(b), r, p, *np.quantile(cor, [0.025, 0.975])])
r = pd.DataFrame(rs, columns=["variable", "n", "rho", "P", "lower", "upper"])
r["BH"] = multipletests(r.P, method="fdr_bh")[1]
print(r.to_string(index=False))
save(r, "clinical")
for sub in [a, d[d.case == 0]]:
    print(sub.asthma.unique())
    reg(sub, "logFeNO", "NOS2")
    print("Spearman", st.spearmanr(sub.NOS2, sub.feno, nan_policy="omit"))
for mod in [adj + " + step", adj + " + step + T2 + " + " + ".join(markers)]:
    reg(a, "logFeNO", "NOS2", mod)
    for v in ["bal_eo", "blood_eo_abs", "fev1_pct"]:
        reg(a, v, "NOS2", mod)
reg(a, "logFeNO", "NOS3", adj + " + step")
reg(a, "NOS2", "step", adj)
reg(a[a.current_smok == "N"], "logFeNO", "NOS2", "T2 + step + C(batch) + age + C(sex)")
reg(d, "logFeNO", "NOS2:case", "NOS2 + case + " + adj)
# rank across all measured gene correlations to FeNO, not just hand-picked controls
b = a.dropna(subset="feno")
mat = x.loc[b.description].rank().to_numpy()
rr = st.zscore(b.feno.rank()).to_numpy() @ st.zscore(mat, axis=0) / len(b)
s = pd.Series(rr, index=x.columns)
print(
    "rank abs FeNO",
    s.abs().rank(ascending=False)["NOS2"],
    "of",
    s.notna().sum(),
    s.nlargest(8),
)
save(s, "rho_feno_all")
# separate count matrix by tissue; keep identifiers in GEO not column position
m = read(301357)
m["id"] = m.description.str.split(": ").str[-1]
x = pd.read_csv(raw / "GSE301357_Raw_counts_B_BR_Pl.txt.gz", sep="\t", index_col=0)
assert set(m.id) == set(x.columns) and m.id.is_unique
for t, b in m.groupby("tissue"):
    counts = x[b.id]
    q, sf = median_ratio(counts)
    print(
        t,
        "raw counts NOS2",
        counts.loc["ENSG00000007171"].describe().to_dict(),
        "size",
        sf.min(),
        sf.max(),
    )
    b = b.join(np.log2(1 + sel(q)), on="id")
    b["sub"] = b["sample group"].str.split().str[0]
    b["case"] = (b["sub"] != "Healthy").astype(int)
    print(b.groupby("sub").NOS2.agg(["size", "mean", "std"]))
    contrast("Count301357_" + t, b)
    for l, h in [("Healthy", "T2-high"), ("Healthy", "T2-low"), ("T2-low", "T2-high")]:
        sub = b[b["sub"].isin([l, h])].copy()
        sub["high"] = (sub["sub"] == h).astype(int)
        print(h, "vs", l)
        reg(sub, "NOS2", "high")
        reg(sub, "NOS3", "high")
    sub = b[b["sub"].isin(["T2-high", "T2-low"])].copy()
    sub["high"] = (sub["sub"] == "T2-high").astype(int)
    sub["logCPM"] = (
        np.log2(1 + 1e6 * counts.loc["ENSG00000007171"] / counts.sum())
        .loc[sub.id]
        .values
    )
    reg(sub, "logCPM", "high")
print("Sensitivity to recruitment source, exclude sources without controls")
reg(
    d[d.site.isin(["ABRIDGE", "CABFIR"])],
    "NOS2",
    "case",
    "C(site) + age + C(sex) + C(batch) + C(current_smok)",
)
reg(
    a,
    "logFeNO",
    "NOS2",
    "C(site) + T2 + step + C(batch) + age + C(sex) + C(current_smok)",
)
# Microarray cohorts
m = array(67472)
m.age = m.age.astype(float)
m["case"] = (m["disease state"] == "asthma").astype(int)
m["sub"] = m["th2 group"].replace("", "control")
adj = "age + C(gender)"
print(m.groupby("sub").NOS2.agg(["size", "mean", "std"]))
contrast("Air67472", m, adj)
for l, h in [("control", "high"), ("control", "low"), ("low", "high")]:
    sub = m[m["sub"].isin([l, h])].copy()
    sub["high"] = (sub["sub"] == h).astype(int)
    print(h, "vs", l)
    for gene in nos:
        reg(sub, gene, "high", adj)
    reg(sub, "NOS2", "high", adj + " + " + " + ".join(markers))
m = array(63142)
m["case"] = (m.individual != "control").astype(int)
m["sev"] = (m.individual == "severe asthmatic").astype(int)
print(m.groupby("individual").NOS2.agg(["size", "mean", "std"]))
contrast("Bronch63142", m)
contrast("Sev63142", m[m.case == 1], group="sev")
m["id"] = m.description.str.extract(r"name: ([^_ ]+)")[0]
n = array(43696)
n["id"] = n.title.str.split().str[-1]
print(
    "overlap labels:",
    len(set(n.id) & set(m.id)),
    len(n),
    m.id.nunique(),
    n.id.nunique(),
)
n["case"] = (n["disease state"] != "Control").astype(int)
n["sev"] = (n["disease state"] == "Severe Asthma").astype(int)
n.age = n.age.astype(float)
print(n.groupby("disease state").NOS2.agg(["size", "mean", "std"]))
contrast("Bronch43696", n, adj)
contrast("Sev43696", n[n.case == 1], adj, "sev")
m = array(41861)
print("41861 NOS2 probe available:", "NOS2" in m.columns)
m = array(89809)
m["case"] = m.source_name.str.contains("asthmatic").astype(int)
m["sev"] = m.source_name.str.contains("severe").astype(int)
m["age"] = m["age (yrs)"].astype(float)
m["ics"] = np.log2(1 + m["ics dose"].astype(float))
m["ocs"] = m["ocs dose"].astype(float)
m["site"] = m.source_name.str.split().str[0]
adj = "age + C(sex) + C(smoking)"
print(
    "excluded conflicting tissue-ID",
    m[m.duplicated(["site", "subject_id"], keep=False)].title.to_list(),
)
m = m[~m.duplicated(["site", "subject_id"], keep=False)].copy()
for t, b in m.groupby("site"):
    assert b.subject_id.is_unique
    contrast(t + "89809", b, adj)
    if t == "Epithelial":
        print(b.groupby("source_name")[["NOS2", "ics", "ocs"]].mean().to_string())
        contrast("Sev89809", b[b.case == 1], adj, "sev")
        reg(b[b.case == 1], "NOS2", "sev", adj + " + ics + ocs")
        reg(b, "NOS2", "case", adj + " + ics + ocs")
        print(pd.crosstab(b.source_name, b["ics dose"]))
for t in ["Bronchoalveolar", "Induced"]:
    p = m.pivot(index="subject_id", columns="site", values="NOS2")[
        ["Epithelial", t]
    ].dropna()
    p["diff"] = p.Epithelial - p[t]
    p = p.join(
        m.drop_duplicates("subject_id").set_index("subject_id")[
            ["age", "sex", "case", "smoking"]
        ]
    )
    print("paired Epithelial minus", t)
    reg(p, "diff", "case", adj)
# paired steroid class perturbation and smoking control, overlap with 67472 possible
m = array(4302)
m["grp"] = m["sample type"]
m["id"] = m.title.str.upper().str.replace(r"A2$", "A", regex=True)
m["T2"] = score(m)
print(m.groupby("grp").NOS2.agg(["size", "mean", "std"]))
b = m[m.grp.isin(["Asthmatic at baseline", "Healthy control", "Smoker"])].copy()
b["case"] = (b.grp == "Asthmatic at baseline").astype(int)
b["smk"] = (b.grp == "Smoker").astype(int)
reg(b, "NOS2", "case", "smk")
reg(b, "NOS2", "smk", "case")
a = m[m.grp.str.contains("after")].set_index("id")
b = m[m.grp == "Asthmatic at baseline"].set_index("id")
assert a.index.is_unique and b.index.is_unique and set(a.index) <= set(b.index)
z = a[genes + ["T2"]] - b.loc[a.index, genes + ["T2"]]
z["drug"] = a.grp.str.contains("Flovent").astype(int)
print("change", z.groupby("drug")[nos + ["T2", "FKBP5", "TSC22D3"]].mean())
for gene in nos + ["T2", "FKBP5", "TSC22D3", "DUSP1", "POSTN", "CLCA1", "SERPINB2"]:
    z["baseline"] = b[gene]
    reg(z, gene, "drug")
    reg(z, gene, "drug", "baseline")
save(m, "steroid4302")
save(z.drop(columns="baseline"), "paired4302")
ct = pd.DataFrame(
    contrasts, columns="study gene predictor adjustment n effect lo hi p".split()
)
save(ct, "all_contrasts")
