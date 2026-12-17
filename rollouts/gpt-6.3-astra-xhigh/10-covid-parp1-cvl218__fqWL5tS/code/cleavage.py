from core import *

p = pd.read_csv(raw / "PXD021152_peptides.txt", sep="\t", low_memory=False)
p = p[
    (p["Reverse"] != "+")
    & (p["Potential contaminant"] != "+")
    & (p.PEP < 0.01)
    & (p["Unique (Proteins)"] == "yes")
    & p.Proteins.str.startswith("sp|", na=False)
    & p.Proteins.str.endswith("_HUMAN", na=False)
]
z = p.filter(regex="^Reporter intensity corrected ")
z = np.log2(z.where(z > 0))
labels = pd.read_csv(next(raw.glob("PXD021152_*csv")), index_col=0)
z.columns = [
    labels.columns[labels.loc["Channel Number"].astype(int) == i][0]
    for i in range(1, 17)
]
z = z.filter(regex="^24h_").dropna()
p = p.loc[z.index].copy()
print("eligible", p.shape)
z = z.sub(z.median(axis=0), axis=1)
p["name"] = p.Proteins.str.split("|").str[-1]
p["class"] = np.select(
    [
        p["Start position"] <= 2,
        (p["Start position"] > 3) & (p["Amino acid before"] == "D"),
        p["Start position"] > 3,
    ],
    ["Nterm", "afterD", "internal"],
    default="other",
)
print(p["class"].value_counts())
keep = p["class"] != "other"
z = z.loc[keep]
p = p[keep]
z = (
    z.join(p[["name", "Start position", "class"]])
    .groupby(["name", "Start position", "class"])
    .median()
)
z["delta"] = z.filter(regex="^24h_[ABC]$").mean(axis=1) - z.filter(
    regex="^24h_Mock"
).mean(axis=1)
z.to_csv(out / "termini.tsv", sep="\t")
print("medians", z.groupby("class").delta.median())
print(
    "controls:",
    z.loc[
        z.index.get_level_values("name").isin(
            ["PARP1_HUMAN", "K1C18_HUMAN", "CASP3_HUMAN", "CASP7_HUMAN"]
        )
    ]
    .query('`class`!="internal"')
    .round(3)
    .to_string(),
)
print("per channel median after-D minus internal", end=" ")
c = z.groupby("class").median().drop(columns="delta")
d = c.loc["afterD"] - c.loc["internal"]
print(d.round(4))
print(wel(d.filter(regex="^24h_[ABC]$"), d.filter(regex="^24h_Mock")))
rows = []
for (name, pos, kind), s in z.iterrows():
    if kind != "afterD":
        continue
    rows.append(
        dict(
            name=name,
            pos=pos,
            **wel(s.filter(regex="^24h_[ABC]$"), s.filter(regex="^24h_Mock")),
        )
    )
t = pd.DataFrame(rows)
t["q"] = bh(t.p)
t.to_csv(out / "afterD.tsv", sep="\t", index=False)
print("after D q<.05", len(t[t.q < 0.05]), "positive", len(t[(t.q < 0.05) & (t.b > 0)]))
print(t.query('name=="K1C18_HUMAN"').round(4).to_string(index=False))
print(t.sort_values("p").head(6).round(4).to_string(index=False))
