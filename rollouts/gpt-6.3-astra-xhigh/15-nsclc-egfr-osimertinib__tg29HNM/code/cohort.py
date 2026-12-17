import pandas as pd, numpy as np
from pathlib import Path

raw = Path("/app/data/raw")
tab = Path("/app/analysis/tables")
m = pd.read_csv(raw / "Model.csv").set_index("ModelID")
m = m[m.OncotreeCode.isin(["LUAD", "NSCLC", "LUAS", "LUSC", "LCLC", "NSCLCPD"])].copy()
cols = "Chrom Pos Ref Alt AF DP RefCount AltCount VariantInfo DNAChange ProteinChange HugoSymbol Exon VepImpact ModelID".split()
v = pd.read_csv(raw / "OmicsSomaticMutations.csv", usecols=cols, low_memory=False)
m["nmut"] = v.ModelID.value_counts()
v = v[v.ModelID.isin(m.index)]
e = v[v.HugoSymbol == "EGFR"].join(m.StrippedCellLineName, on="ModelID")
e.to_csv(tab / "alleles.csv", index=False)
print(
    e[
        [
            "ModelID",
            "StrippedCellLineName",
            "Pos",
            "Ref",
            "Alt",
            "ProteinChange",
            "Exon",
            "VariantInfo",
            "AF",
            "DP",
        ]
    ].to_string(index=False)
)
print(m.query('OncotreeCode=="LUAD"').nmut.describe())
print(
    "uncalled",
    m.query('OncotreeCode=="LUAD" and nmut!=nmut').StrippedCellLineName.tolist(),
)
v[
    v.HugoSymbol.isin(
        [
            "EGFR",
            "KRAS",
            "BRAF",
            "NRAS",
            "ERBB2",
            "MET",
            "ALK",
            "PIK3CA",
            "TP53",
            "STK11",
            "PTEN",
        ]
    )
].to_csv(tab / "lung_calls.csv", index=False)
m[
    [
        "PatientID",
        "CellLineName",
        "StrippedCellLineName",
        "OncotreeCode",
        "SangerModelID",
        "EngineeredModel",
        "nmut",
    ]
].to_csv(tab / "models.csv")
