import os, pandas as pd, numpy as np
from pathlib import Path

os.chdir(Path(__file__).resolve().parent)
p = next(Path("raw").glob("Baricitinib_evidence.txt*"))
d = pd.read_csv(
    p,
    sep="\t",
    usecols=[
        "Sequence",
        "Proteins",
        "Experiment",
        "Raw file",
        "Type",
        "Intensity",
        "PEP",
        "MS/MS Count",
        "MS/MS Scan Number",
        "Mass Error [ppm]",
        "Score",
        "Modified sequence",
        "Charge",
        "Reverse",
        "Potential contaminant",
    ],
    low_memory=False,
)
d = d[(d.Proteins == "Q2M2I8") & (~d.Experiment.str.startswith("c"))]
d.to_csv("tables/raw_evidence.tsv", sep="\t", index=False)
seq = "".join(Path("raw/AAK1.fa").read_text().splitlines()[1:])
m = d.loc[
    (d["MS/MS Count"] >= 1)
    & (d.PEP <= 0.01)
    & d["MS/MS Scan Number"].notna()
    & (d.Intensity > 0)
    & d.Reverse.isna()
    & d["Potential contaminant"].isna()
].copy()
assert all(s in seq for s in m.Sequence)
print(
    "in-run fragmentation; PEP <=.01; observed sequence counts",
    m.groupby("Experiment").Sequence.nunique().to_dict(),
)
print("MS/MS counts", m.groupby("Experiment")["MS/MS Count"].sum().to_dict())
sf = pd.read_csv("tables/dose.tsv", sep="\t")
sf.index = ["DMSO"] + [str(n) + "nM" for n in sf.nM[1:]]
m["scaled"] = m.Intensity / m.Experiment.map(sf.background)
paired = m.pivot_table(
    index=["Sequence", "Modified sequence", "Charge"],
    columns="Experiment",
    values="scaled",
    aggfunc="sum",
).reindex(columns=sf.index)
paired.to_csv("tables/in_run.tsv", sep="\t")
for dose in sf.index[1:]:
    ratio = (paired[dose] / paired.DMSO).dropna()
    v = ratio.groupby(level=0).median()
    print(
        dose,
        "ions",
        len(ratio),
        "sequences",
        len(v),
        "lower",
        sum(v < 1),
        "median",
        v.median(),
    )
    if dose == "300nM":
        print(v.round(3).to_string())
