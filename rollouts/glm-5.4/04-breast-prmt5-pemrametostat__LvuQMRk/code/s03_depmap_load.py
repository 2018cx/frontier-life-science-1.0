"""
Link 1, data preparation.  Reads raw DepMap Public 24Q2 tables and writes a compact
per-model table for breast (and all) lines:
  PRMT5 gene effect, RB1 / ESR1 status, ER status from ESR1 expression, controls.
"""
import json, pickle
import numpy as np
import pandas as pd

D = "/app/data/raw/depmap24q2"
OUT = "/app/analysis/tables"

def load(fname, cols=None):
    if cols is None:
        return pd.read_csv(f"{D}/{fname}", index_col=0, low_memory=False)
    header = list(pd.read_csv(f"{D}/{fname}", nrows=0).columns)
    keep = [c for c in header[1:] if any(c.split(" (")[0] == g for g in cols)]
    return pd.read_csv(f"{D}/{fname}", index_col=0, usecols=[header[0]] + keep, low_memory=False)

model = pd.read_csv(f"{D}/Model.csv", index_col="ModelID", low_memory=False)
ge = pd.read_csv(f"{D}/CRISPRGeneEffect.csv", index_col=0, low_memory=False)
print("gene effect matrix:", ge.shape)
expr = load("OmicsExpressionProteinCodingGenesTPMLogp1.csv",
            ["ESR1", "RB1", "PRMT5", "PGR", "ERBB2", "CDKN2A", "TP53", "MYC", "MTAP", "CDKN1A", "E2F1", "E2F3", "CCNE1", "CCND1"])
mut = load("OmicsSomaticMutationsMatrixDamaging.csv",
           ["RB1", "TP53", "ESR1", "CDKN2A", "PIK3CA", "PTEN", "MYC", "MTAP", "CDKN1A", "CCNE1", "FBXW7", "TP53BP1"])
noness = pd.read_csv(f"{D}/AchillesNonessentialControls.csv", index_col=0, low_memory=False)
ess = pd.read_csv(f"{D}/AchillesCommonEssentialControls.csv", index_col=0, low_memory=False)
try:
    cn = load("OmicsCNGene.csv", ["RB1", "PRMT5", "MTAP", "CDKN2A"])
    have_cn = True
except Exception as e:
    print("copy number not available yet:", e)
    have_cn = False

genes = [c for c in ge.columns]
short = lambda c: c.split(" (")[0]
gidx = {short(c): c for c in ge.columns}

df = pd.DataFrame(index=ge.index)
df["PRMT5"] = ge[gidx["PRMT5"]]
df["lineage"] = model["OncotreeLineage"]
df["disease"] = model["OncotreePrimaryDisease"]
df["subtype"] = model["OncotreeSubtype"]
df["subtype_legacy"] = model["LegacyMolecularSubtype"]
df["subtype_legacy_er"] = model["LegacySubSubtype"]
df["name"] = model["CellLineName"]
df["screened"] = "Achilles/Avana 24Q2"
for g in expr.columns:
    df["expr_" + short(g)] = expr[g]
for g in mut.columns:
    df["mut_" + short(g)] = mut[g]
if have_cn:
    for g in cn.columns:
        df["cn_" + short(g)] = cn[g]
# screen-quality controls: mean effect of non-essential and common-essential genes
ne = [c for c in noness.index if c in ge.columns]
ce = [c for c in ess.index if c in ge.columns]
df["mean_nonessential"] = ge[ne].mean(1)
df["mean_common_essential"] = ge[ce].mean(1)
print(f"controls used: {len(ne)} non-essential genes, {len(ce)} common-essential genes")
# per-library screens (independent Sanger KY library) for replication
hdr = list(pd.read_csv(f"{D}/ScreenGeneEffect.csv", nrows=0).columns)
pcol = [c for c in hdr if c.startswith("PRMT5 (")][0]
scr = pd.read_csv(f"{D}/ScreenGeneEffect.csv", usecols=[hdr[0], pcol], low_memory=False).set_index(hdr[0])
smap = pd.read_csv(f"{D}/CRISPRScreenMap.csv").set_index("ScreenID")
ps = scr[pcol].to_frame("v")
ps["library"] = [i.split(".")[-1] for i in ps.index]
ps["ModelID"] = smap.loc[ps.index, "ModelID"].values
for lib in sorted(ps.library.unique()):
    df[f"PRMT5_Screen_{lib}"] = ps[ps.library == lib].groupby("ModelID")["v"].mean()
df.to_pickle("/app/analysis/depmap24q2_permodel.pkl")
print(df.shape, df["lineage"].value_counts().head(8).to_dict())
print(df[df.lineage == "Breast"].head())
json.dump({"n_models": int(df.shape[0]), "have_cn": have_cn, "n_nonessential": len(ne), "n_common_essential": len(ce)},
          open(f"{OUT}/depmap_load_summary.json", "w"), indent=1)
