import pandas as pd, numpy as np, os
from panels import *

os.chdir("/app/analysis")
wanted = ["BUB1"] + sac + mit + rep + hk
d = pd.read_csv(
    "raw/CRISPRGeneEffect.csv",
    usecols=lambda c: c == "Unnamed: 0" or c.split(" ")[0] in wanted,
    index_col=0,
)
d.columns = d.columns.str.split().str[0]
assert d.columns.is_unique
print(d.shape, d.columns.to_list())
d.to_csv("chronos.tsv", sep="\t")
m = pd.read_csv("raw/Model.csv", index_col=0)
z = d.join(m[["CellLineName", "OncotreePrimaryDisease", "OncotreeLineage"]])
print(
    "pleural",
    z.loc[z.OncotreeLineage == "Pleura", ["CellLineName", "BUB1"] + sac]
    .round(3)
    .to_string(),
)
print(
    "non-cancer",
    z.loc[
        z.OncotreePrimaryDisease == "Non-Cancerous",
        ["CellLineName", "BUB1", "OncotreeLineage"],
    ]
    .round(3)
    .to_string(),
)
print(
    "other",
    z.loc[
        (z.OncotreeLineage != "Pleura") & (z.OncotreePrimaryDisease != "Non-Cancerous"),
        "BUB1",
    ].describe(),
)
