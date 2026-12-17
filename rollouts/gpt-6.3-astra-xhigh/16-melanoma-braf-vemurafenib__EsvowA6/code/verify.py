from fetch import D, A
import hashlib, json, pandas as pd, numpy as np
from rdkit import Chem
import re, glob

T = A / "tables"
for name in ["depmap25", "prism9393293"]:
    rec = json.load(open(D / (name + ".json")))
    print(rec["title"])
    for f in rec["files"]:
        nn = {
            51063575: "guide-test",
            20237742: "prism_mfi.csv",
            20237760: "prism_reps.csv",
        }.get(f["id"], f["name"])
        p = D / nn
        if p.exists() and f["id"] in [
            51063575,
            51065828,
            51063560,
            51063566,
            51065297,
            51065732,
            51064667,
            51065333,
            20237742,
            20237760,
            20237769,
        ]:
            with p.open("rb") as inp:
                ok = hashlib.file_digest(inp, "md5").hexdigest() == f["computed_md5"]
            print(nn, f["id"], "MD5 ok", ok)
            assert ok
s = [
    v
    for v in (D / "small_molecules.sdf").read_text().split("$$$$")
    if "HMSL10068\n" in v
]
print("HMSL10068", len(s))
for item in s:
    smiles = re.search(r"> <smiles>\n(.*)\n", item).group(1)
    print(Chem.MolToInchiKey(Chem.MolFromSmiles(smiles)))
x = pd.read_csv(T / "tcga.csv")
v = x[x.V600E]
print(
    "normal alt max",
    v.normalAlt.max(),
    "strict cases",
    len(v[(v.tumorAlt >= 5) & (v.normalDP >= 10) & (v.normalAlt == 0)]),
)
for p in ["E", "WT"]:
    k = pd.read_csv(T / "prism.csv")
    k = k[k.mel & (k.genotype == p)].dropna(subset="vemurafenib_MTS010")
    print("unique MTS lines/patients", p, len(k), k.PatientID.nunique())
for chain in ["3og7", "4rzv"]:
    f = (D / (chain + ".pdb")).read_text().splitlines()
    print(chain, [s.strip() for s in f if s.startswith("COMPND") and "DOMAIN" in s])
    print(
        [s.strip() for s in f if s.startswith(("REMARK 465", "SEQADV")) and "600 " in s]
    )
d = pd.read_csv(T / "protein_lfc.csv")
t = d[
    (d.genotype == "E")
    & (d.Compound == "Vemurafenib")
    & (d["Drug Concentration"] == 1)
    & (d["Time Point"] == 1)
]
print("1 h 1 uM both negative", ((t.pERK < 0) & (t.pMEK < 0)).sum(), "of", len(t))
print("1 h pERK min max", t.pERK.min(), t.pERK.max())
print(
    "genotype K2 and A375",
    pd.read_csv(T / "mutcalls.csv").query('ModelID in ["ACH-002147","ACH-000219"]')[
        ["ModelID", "ProteinChange", "DP", "AltCount"]
    ],
)
print("BRAF mutant line support")
mm = pd.read_csv(T / "models.csv")
mc = pd.read_csv(T / "mutcalls.csv")
f = pd.read_csv(T / "braf_cn.csv")
print(
    mc[(mc.ProteinChange == "p.V600E") & mc.ModelID.isin(f.ModelID)][
        ["DP", "AltCount"]
    ].min()
)
