from fetch import D, A
import pandas as pd, numpy as np

T = A / "tables"
partial = pd.read_csv(T / "mutcalls.csv")
fields = partial.columns
allraw = pd.read_csv(D / "OmicsSomaticMutations.csv", usecols=fields, low_memory=False)
d = allraw[allraw.HugoSymbol.isin(["BRAF", "NRAS"])]
print("full vs range", len(d), len(partial))
k = ["ModelID", "HugoSymbol", "Chrom", "Pos", "Ref", "Alt", "ProteinChange"]
dif = d.merge(partial, on=k, how="outer", indicator=True).query('_merge!="both"')
print("mismatches", len(dif))
print(dif[k].head())
m = pd.read_csv(T / "models.csv")
print("models missing from variant records", len(set(m.ModelID) - set(allraw.ModelID)))
print("mel missing", m[m.mel & ~m.ModelID.isin(allraw.ModelID)].ModelID.tolist())
print(
    "V600E definition",
    d[(d.ProteinChange == "p.V600E") & d.ModelID.isin(m.loc[m.mel, "ModelID"])]
    .groupby(["Chrom", "Pos", "Ref", "Alt"])
    .size(),
)
print(
    "calls per mel model",
    allraw.groupby("ModelID").size().reindex(m[m.mel].ModelID).describe(),
)
print("actual overlap", pd.crosstab(m[m.mel].genotype, m[m.mel].Nhot))
print("duplicates", d.duplicated(k).sum())
