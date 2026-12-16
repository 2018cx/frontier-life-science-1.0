#!/usr/bin/env python3
"""Compound identity and computed chemistry from PubChem 3-D SDF records.

Nothing here is taken from a pharmacology source: formula, connectivity and stereo come from
the PubChem structure record, descriptors are computed with RDKit, and the omeprazole-family
substructure motifs are SMARTS written for this analysis.
"""
import glob, json, os
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors
from rdkit.Chem import AllChem
from rdkit.DataStructs import TanimotoSimilarity
from rdkit import DataStructs

RDLogger.DisableLog("rdApp.*")
RAW = "/app/data/raw"
OUT = "/app/analysis/out"
os.makedirs(OUT, exist_ok=True)
log = open(os.path.join(OUT, "chemistry_log.txt"), "w")


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s); log.write(s + "\n")


MOTIFS = {
    "sulfoxide S(=O)": "[#16](=O)",
    "benzylic CH2-S(=O)": "[#6;a]-[CH2]-[#16](=O)",
    "1H-benzimidazole": "c1nc2ccccc2[nH]1",
    "pyridine": "c1ccncc1",
    "aryl methoxy": "c-OC",
    "sulfide (no =O)": "[#16;X3](~[#6])(~[#6])",
}
rows, mols = [], {}
for p in sorted(glob.glob(os.path.join(RAW, "pubchem_*_*.sdf"))):
    name = os.path.basename(p).split("_")[1]
    m = Chem.MolFromMolFile(p, removeHs=False, sanitize=True)
    if m is None:
        say("could not parse", p); continue
    mols[name] = m
    props = {}
    pj = p.replace(".sdf", "_props.json")
    if os.path.exists(pj):
        props = json.load(open(pj))["PropertyTable"]["Properties"][0]
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    fp = AllChem.GetMorganFingerprintAsBitVect(m, 2, 2048)
    row = dict(name=name, cid=props.get("CID"), formula_pubchem=props.get("MolecularFormula"),
               formula_rdkit=rdMolDescriptors.CalcMolFormula(m), MW_rdkit=round(Descriptors.MolWt(m), 2),
               MW_pubchem=props.get("MolecularWeight"), XLogP3_pubchem=props.get("XLogP3"),
               Crippen_logP=round(Descriptors.MolLogP(m), 2), TPSA=round(Descriptors.TPSA(m), 1),
               HBD=rdMolDescriptors.CalcNumHBD(m), HBA=rdMolDescriptors.CalcNumHBA(m),
               rot_bonds=rdMolDescriptors.CalcNumRotatableBonds(m), formal_charge=Chem.GetFormalCharge(m),
               heavy_atoms=m.GetNumHeavyAtoms(), inchikey_rdkit=Chem.MolToInchiKey(m),
               inchikey_pubchem=props.get("InChIKey"),
               stereo_centers=Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False),
               smiles_isomeric=Chem.MolToSmiles(m, isomericSmiles=True))
    for k, sma in MOTIFS.items():
        patt = Chem.MolFromSmarts(sma)
        row[k] = len(m.GetSubstructMatches(patt))
    rows.append(row)
df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT, "compound_descriptors.tsv"), sep="\t", index=False)
say(df.drop(columns=["smiles_isomeric"]).to_string(index=False))
say("\nisomeric SMILES from PubChem 3D records:")
for n, m in mols.items():
    say(f"  {n:12s} {Chem.MolToSmiles(m, isomericSmiles=True)}")

say("\nInChIKey agreement RDKit-vs-PubChem:")
for _, r in df.iterrows():
    say(f"  {r['name']:12s} {r['inchikey_rdkit'] == r['inchikey_pubchem']}  {r['inchikey_rdkit']}")

if len(mols) > 1:
    names = list(mols)
    fps = [AllChem.GetMorganFingerprintAsBitVect(mols[n], 2, 2048) for n in names]
    sim = pd.DataFrame([[round(DataStructs.TanimotoSimilarity(a, b), 3) for b in fps] for a in fps], index=names, columns=names)
    sim.to_csv(os.path.join(OUT, "compound_tanimoto.tsv"), sep="\t")
    say("\nMorgan(2,2048) Tanimoto similarity")
    say(sim.to_string())

# 2-D drawing needs libXrender (absent here); figure skipped.
log.close()
