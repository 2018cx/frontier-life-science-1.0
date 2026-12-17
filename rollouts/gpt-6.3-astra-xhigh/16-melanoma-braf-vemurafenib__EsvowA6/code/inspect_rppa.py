from fetch import A, D
import pandas as pd

T = A / "tables"
data = pd.read_excel(
    D / "Screen20218_RPPA.xls",
    sheet_name="Data",
    usecols=lambda col: not col.startswith("Normalized"),
)
data.to_csv(T / "rppa.csv.gz", index=False)
t = data[data.Compound == "Vemurafenib"]
print(data.shape, data.Compound.value_counts(dropna=False))
print(data["Control Type"].value_counts(dropna=False))
print(data.iloc[-1, :17])
print(t.groupby(["Time Point", "Scanner/Software"]).size())
print(
    t.Replicate.unique(),
    t.Exclude.value_counts(dropna=False),
    t["Drug Concentration"].value_counts(),
)
print(t.groupby(["Cell line", "Time Point"])["pERK(T202/Y204)"].count().unstack())
