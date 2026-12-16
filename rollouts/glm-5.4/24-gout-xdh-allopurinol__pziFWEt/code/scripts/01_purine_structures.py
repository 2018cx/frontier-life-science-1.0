#!/usr/bin/env python3
"""Offline structural chemistry of allopurinol / oxypurinol versus XDH substrates.

NOTE ON INPUTS: no structure file could be downloaded (network unreachable), so the
molecules are built from SMILES written by the analyst from the IUPAC names.
They are NOT verified against PubChem. Each graph is checked internally:
formula, ring count and ring sizes are printed and saved.
"""
import os, sys
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, Descriptors, rdFingerprintGenerator, rdMolAlign, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize
X = rdMolStandardize.TautomerEnumerator()
RDLogger.DisableLog('rdApp.*')

OUT = "/app/analysis/tables"
os.makedirs(OUT, exist_ok=True)

# name: (role, SMILES drawn from the IUPAC name; unverified against PubChem)
MOLS = {
    "hypoxanthine": ("XDH substrate (step 1)", "[nH]1cnc2c(c1=O)[nH]cn2"),
    "xanthine":     ("XDH substrate (step 2) / product (step 1)", "O=c1[nH]c2[nH]cnc2c(=O)[nH]1"),
    "uric acid":    ("XDH product (step 2)", "N1C(=O)NC2=C(C1=O)NC(=O)N2"),
    "adenine":      ("decoy: purine base without C-H flanked by two ring N", "Nc1ncnc2[nH]cnc12"),
    "guanine":      ("decoy: oxopurine", "Nc1nc(=O)c2[nH]cnc2[nH]1"),
    "caffeine":     ("decoy: N-methylated xanthine (C8-H still present)", "Cn1c(=O)c2c(ncn2C)n(C)c1=O"),
    "allopurinol":  ("drug", "C1=NNC2=C1C(=O)NC=N2"),
    "oxypurinol":   ("oxidised allopurinol (+O)", "C1=NNC2=C1C(=O)NC(=O)N2"),
}
mols = {}
for name, (role, smi) in MOLS.items():
    m = Chem.MolFromSmiles(smi)
    if m is None:
        print(f"FAILED to parse {name}: {smi}"); sys.exit(1)
    m.SetProp("_Name", name)
    mols[name] = m

def ring_sizes(m):
    return sorted(len(r) for r in m.GetRingInfo().AtomRings())

rows = []
for name, m in mols.items():
    rows.append(dict(name=name, role=MOLS[name][0],
                     formula=rdMolDescriptors.CalcMolFormula(m),
                     mw=round(Descriptors.MolWt(m), 2),
                     heavy_atoms=m.GetNumHeavyAtoms(),
                     ring_sizes="/".join(map(str, ring_sizes(m))),
                     HBD=rdMolDescriptors.CalcNumHBD(m), HBA=rdMolDescriptors.CalcNumHBA(m),
                     TPSA=round(rdMolDescriptors.CalcTPSA(m), 1),
                     cLogP=round(Descriptors.MolLogP(m), 2),
                     canonical_smiles=Chem.MolToSmiles(m)))
df = pd.DataFrame(rows)
df.to_csv(f"{OUT}/structure_checks.csv", index=False)
print("== structure checks ==")
print(df.drop(columns=["role"]).to_string(index=False))

# ---- constitutional-isomer test (same formula, different connectivity) ------
print("\n== isomer pairs ==")
for a, b in [("allopurinol", "hypoxanthine"), ("oxypurinol", "xanthine"),
             ("allopurinol", "xanthine"), ("hypoxanthine", "guanine")]:
    fa, fb = rdMolDescriptors.CalcMolFormula(mols[a]), rdMolDescriptors.CalcMolFormula(mols[b])
    ga = Chem.MolToSmiles(Chem.RemoveHs(mols[a]))
    gb = Chem.MolToSmiles(Chem.RemoveHs(mols[b]))
    print(f"{a} vs {b}: formula {fa} / {fb} -> same_formula={fa == fb}; same_graph={ga == gb}")

# ---- hydroxylation rule: sp2 ring C-H flanked by two ring nitrogens ---------
print("\n== sp2 ring C-H flanked by two ring N (sites a purine-hydroxylating enzyme could attack) ==")
patt = Chem.MolFromSmarts("[#7;R]-,:[#6;R;H1]-,:[#7;R]")
sites = {}
for name, m in mols.items():
    hits = m.GetSubstructMatches(patt)
    sites[name] = [h[1] for h in hits]
    print(f"{name:13s} {len(hits)} site(s)")

# apply the hydroxylation (C-H -> C-OH) at each site and compare the product graph
def hydroxylate(m, idx):
    rw = Chem.RWMol(m)
    a = rw.GetAtomWithIdx(idx)
    for nbr in list(a.GetNeighbors()):
        if nbr.GetAtomicNum() == 1:
            rw.RemoveAtom(nbr.GetIdx()); break
    o = Chem.Atom(8); o.SetNoImplicit(True); o.SetNumExplicitHs(1); o.SetNumRadicalElectrons(0)
    j = rw.AddAtom(o)
    rw.AddBond(idx, j, Chem.BondType.SINGLE)
    p = rw.GetMol(); Chem.SanitizeMol(p)
    return Chem.MolToSmiles(X.Canonicalize(Chem.RemoveHs(p)))

print("\n== products of hydroxylating the first eligible site ==")
prod = {}
for name, m in mols.items():
    if sites[name]:
        prod[name] = [hydroxylate(m, i) for i in sites[name]]
        tgt = {s: Chem.MolToSmiles(X.Canonicalize(Chem.RemoveHs(x))) for s, x in mols.items()}
        for sm in prod[name]:
            match = [k for k, v in tgt.items() if v == sm]
            print(f"{name:13s} + O -> {sm:35s} matches: {match}")

# ---- similarity to the substrates -------------------------------------------
print("\n== similarity to XDH substrates (Morgan r=2, 2048-bit Tanimoto) ==")
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
fps = {k: gen.GetFingerprint(v) for k, v in mols.items()}
sim = pd.DataFrame(index=list(mols), columns=list(mols), dtype=float)
for a in mols:
    for b in mols:
        sim.loc[a, b] = round(DataStructs.TanimotoSimilarity(fps[a], fps[b]), 3)
sim.to_csv(f"{OUT}/tanimoto.csv")
print(sim.loc[["allopurinol", "oxypurinol"], ["hypoxanthine", "xanthine", "uric acid", "guanine", "adenine", "caffeine"]].to_string())

# ---- size/shape comparison (no atom correspondence needed) ------------------
def lowest_3d(m, n=20):
    mh = Chem.AddHs(m)
    ps = AllChem.ETKDGv3(); ps.randomSeed = 0xf00d
    cids = list(AllChem.EmbedMultipleConfs(mh, numConfs=n, params=ps))
    if not cids:
        return None
    res = AllChem.MMFFOptimizeMoleculeConfs(mh, maxIters=2000)
    k = min(range(len(res)), key=lambda t: res[t][1])
    out = Chem.Mol(mh); out.RemoveAllConformers(); out.AddConformer(mh.GetConformer(cids[k]), assignId=True)
    return out

def extents(m3d):
    """heavy-atom extent (A) along the three principal axes + radius of gyration"""
    mh = Chem.RemoveHs(m3d)
    xyz = mh.GetConformer().GetPositions()
    xyz = xyz - xyz.mean(axis=0)
    w, v = np.linalg.eigh(np.cov(xyz.T))
    proj = xyz @ v
    ext = (proj.max(axis=0) - proj.min(axis=0))[::-1]   # longest first
    return ext, float(np.sqrt((xyz**2).sum(axis=1).mean()))

print("\n== heavy-atom extents along principal axes (A) and Rg, lowest-energy MMFF conformer ==")
import numpy as np
shape = {}
for name in mols:
    m3 = lowest_3d(mols[name])
    if m3 is None:
        print(name, "3D embedding failed"); continue
    ext, rg = extents(m3)
    shape[name] = dict(ext1=round(ext[0], 2), ext2=round(ext[1], 2), ext3=round(ext[2], 2), Rg=round(rg, 2))
    print(f"{name:13s} extents {ext[0]:.2f} x {ext[1]:.2f} x {ext[2]:.2f} A   Rg {rg:.2f}")
pd.DataFrame(shape).T.to_csv(f"{OUT}/shape_extents.csv")
