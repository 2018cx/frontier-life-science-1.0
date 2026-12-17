from common import *
import json

# Clinical tabulations; no published comparison statistics used.
trial = json.loads((raw / "NCT00394329.json").read_text())
outcomes = trial["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
for o in outcomes:
    if "Exhaled Nitric Oxide" not in o["title"] and "Exacerbation" not in o["title"]:
        continue
    print(o["title"], o["paramType"], o["unitOfMeasure"])
    r = (
        pd.DataFrame(o["classes"][0]["categories"][0]["measurements"])
        .set_index("groupId")
        .astype(float)
    )
    r["n"] = pd.Series(
        {a["groupId"]: int(a["value"]) for a in o["denoms"][0]["counts"]}
    )
    r["arm"] = [g["title"] for g in o["groups"]]
    print(r)
    for lab, w in [
        ("B-D", [0, 1, 0, -1]),
        ("A-C", [1, 0, -1, 0]),
        ("A-D", [1, 0, 0, -1]),
        ("C-D", [0, 0, 1, -1]),
        ("daily main", [0.5, 0.5, -0.5, -0.5]),
    ]:
        if "spread" in r:
            eff = r.value @ w
            se = np.linalg.norm(r.spread * w)
            print(
                lab,
                "difference",
                round(eff, 4),
                "CI assuming indep.",
                np.round(eff + se * np.array([-1.96, 1.96]), 4),
            )
        else:
            i = np.array(w) > 0
            j = np.array(w) < 0
            a, b, c, d = [v[s].sum() for s in [i, j] for v in [r.value, r.n]]
            rr = (a / b) / (c / d)
            se = np.sqrt(1 / a - 1 / b + 1 / c - 1 / d)
            print(
                lab,
                a,
                b,
                c,
                d,
                "crude fractions",
                np.round([a / b, c / d], 4),
                "RR",
                round(rr, 4),
                "CI",
                np.round(rr * np.exp(np.array([-1.96, 1.96]) * se), 4),
            )
# EPA assay designs only
f = raw / "assay_annotations_invitrodb_v4_3_AUG2025.xlsx"
d = pd.read_excel(f)
ix = (
    d.astype(str)
    .apply(
        lambda x: x.str.contains(
            r"NOS2|iNOS\b|nitric oxide synthase|P35228", case=False
        )
    )
    .any(axis=1)
)
print(
    "EPA annotation hits",
    d.shape,
    d[ix][["aeid", "assay_name", "organism", "assay_function_type"]],
)


# Zebrafish array. Test exact chemical name as deposited, separate orthologs, no assumed human equivalence.
def platform(f):
    p = raw / f"GPL{f}.txt"
    return pd.read_csv(
        p,
        sep="\t",
        skiprows=next(i for i, l in enumerate(open(p)) if l.startswith("ID\t")),
        comment="!",
        quoting=3,
        encoding_errors="ignore",
        dtype=str,
    )


g = platform(14664)
g = g.loc[
    g.GENE_SYMBOL.isin(
        "nos2a nos2b fkbp5 tsc22d3 il1b il6 cxcl8a nos1 actb1 gapdh".split()
    ),
    ["ID", "SEQUENCE", "GENE_SYMBOL"],
]
assert not g.groupby("SEQUENCE").GENE_SYMBOL.nunique().gt(1).any()
for s in [41904, 69444, 84906]:
    m, x = read(s, True)
    x.index = x.index.astype(str)
    if s == 41904:
        a = g.copy()
        m["grp"] = m.title.str.split("-").str[0]
        m["drug"] = m.title.str.contains("Becl").astype(int)
    else:
        p = platform(15180)
        a = p[["ID", "SEQUENCE", "ProbeName"]].merge(
            g.drop_duplicates("SEQUENCE").rename(columns={"ID": "ref_id"}),
            on="SEQUENCE",
        )
        m["grp"] = m.title.str.split(": ").str[-1].str.split("/").str[0]
        m["drug"] = m.title.str.contains("beclo_").astype(int)
        m["block"] = m.title.str[-1]
        x = x * np.log2(10)
    a = a.loc[a.ID.isin(x.index)]
    save(a, str(s) + "fish_map")
    print(
        s,
        "probe sequence counts",
        a.groupby("GENE_SYMBOL").SEQUENCE.nunique().to_dict(),
    )
    d = x.loc[a.ID].groupby(a.set_index("ID").SEQUENCE).mean()
    d = (
        d.groupby(a.drop_duplicates("SEQUENCE").set_index("SEQUENCE").GENE_SYMBOL)
        .mean()
        .T
    )
    m = m.join(d)
    save(m, str(s) + "fish")
    for key, b in m.groupby("grp"):
        print(s, key)
        print(b.groupby("drug")[d.columns].mean().diff().iloc[-1].round(3).to_dict())
        for k in d.columns.intersection(["nos2a", "nos2b", "fkbp5", "il1b"]):
            if s == 41904:
                f1 = b.loc[b.drug == 1, k]
                f0 = b.loc[b.drug == 0, k]
                w = st.ttest_ind(f1, f0, equal_var=False)
                print(
                    k,
                    "n",
                    len(f1),
                    len(f0),
                    "Welch",
                    np.round(
                        [f1.mean() - f0.mean(), *w.confidence_interval(), w.pvalue], 5
                    ),
                )
            else:
                z = b.pivot(index="block", columns="drug", values=k)
                print(k, "blocked", np.round(paired(z[1] - z[0]), 5))
# Lung Nos2 genetic loss in a different inflammatory model. Verify genotype probe signal, do not equate endotoxemia to asthma.
m, x = read(130936, True)
m["stage"] = m.title.map(
    lambda v: "saline" if "control" in v else "7h" if "_7h_" in v else "22h"
)
m["ko"] = (m.genotype != "wild type").astype(int)
a = pd.DataFrame(
    [
        l.split("\t")[:3]
        for l in gzip.open(raw / "GPL339.annot.gz", "rt", errors="ignore")
        if len(l.split("\t")) > 3
    ],
    columns=["probe", "name", "gene"],
)
a = a[
    (a.probe.isin(x.index))
    & a.gene.isin(
        "Nos2 Nos1 Nos3 Il6 Cxcl1 Cxcl2 Ccl2 Cxcl10 Il1b Tnf Gapdh Actb Postn Serpinb2".split()
    )
]
v = x.loc[a.probe].groupby(a.set_index("probe").gene).mean().T
m = m.join(v)
m["panel"] = m[["Il6", "Cxcl1", "Cxcl2", "Ccl2", "Cxcl10"]].mean(axis=1)
print("130936", m.groupby(["stage", "ko"]).size())
print(
    m.groupby(["stage", "ko"])[v.columns.to_list() + ["panel"]]
    .mean()
    .round(3)
    .to_string()
)
save(m, "murine")
save(a, "murine_map")
for k, b in m[m.stage != "saline"].groupby("stage"):
    print(k)
    for gene in ["Nos2", "panel", "Il6", "Cxcl10", "Gapdh"]:
        reg(b, gene, "ko")
