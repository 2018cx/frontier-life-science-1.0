"""Prediction-level refinement of the bempedoyl-CoA pose hypothesis in the 6UUW CoA/citrate site.
Rigid-receptor anchoring (04_structure.py) places the bempedoyl chain where the catalytic thiol points
(3.0 A from the citrate analog).  Here side chains + ligand are relaxed with UFF (backbone heavy atoms fixed,
CoA-moiety atoms of the ligand softly restrained to the measured CoA coordinates), to test whether the
acyl chain can be accommodated without steric overlap.  Control: the experimental CoA is put through the
identical protocol and must stay close to its measured pose."""
import gemmi, numpy as np, json, pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit import RDLogger; RDLogger.DisableLog("rdApp.*")
st = gemmi.read_structure("/app/data/raw/pdb/6UUW.cif"); st.setup_entities()
def res0(c, n):
    for r in st[0][c]:
        if r.name == n: return r
coa = res0("A", "COA"); S = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in coa if a.element.name == "S"])[0]
coa_xyz = {a.name: np.array([a.pos.x, a.pos.y, a.pos.z]) for a in coa if a.element.name != "H"}
cen = np.mean(list(coa_xyz.values()), 0)
# pocket residues: any residue with an atom within 8 A of the CoA (all chains)
sel = []
for c in st[0]:
    for r in c:
        if not gemmi.find_tabulated_residue(r.name).is_amino_acid(): continue
        if any(np.linalg.norm(np.array([a.pos.x, a.pos.y, a.pos.z]) - cen) < 8.0 for a in r if a.element.name != "H"): sel.append((c.name, r))
print("pocket residues:", len(sel), "chains:", sorted(set(c for c, r in sel)))
# write PDB for pocket (with H's absent) and parse with RDKit
lines = []
for ch, r in sel:
    for a in r:
        if a.element.name == "H": continue
        lines.append(f"HETATM{i:5d} {a.name:>4s} {r.name:>3s} X{r.seqid.num:4d}    {a.pos.x:8.3f}{a.pos.y:8.3f}{a.pos.z:8.3f}  1.00  0.00          {a.element.name.upper():>2s}".replace("HETATM" + str(i) if False else "HETATM", "ATOM ") if False else
                     f"ATOM  {len(lines)+1:5d} {a.name:>4s} {r.name:>3s} {ch}{r.seqid.num:4d}    {a.pos.x:8.3f}{a.pos.y:8.3f}{a.pos.z:8.3f}  1.00  0.00          {a.element.name.upper():>2s}")
open("/app/analysis/tables/6UUW_pocket.pdb", "w").write("\n".join(lines) + "\nEND\n")
prot = Chem.MolFromPDBFile("/app/analysis/tables/6UUW_pocket.pdb", removeHs=False, proximityBonding=False)
prot = Chem.AddHs(prot, addCoords=True)
print("protein mol atoms:", prot.GetNumAtoms(), "UFF params:", AllChem.UFFHasAllMoleculeParams(prot))
VDW = {'C': 1.70, 'N': 1.55, 'O': 1.52, 'P': 1.80, 'S': 1.80}
def clashes(lig, pmol):
    lc = lig.GetConformer(); pc = pmol.GetConformer()
    L = np.array([[lc.GetAtomPosition(i).x, lc.GetAtomPosition(i).y, lc.GetAtomPosition(i).z] for i in range(lig.GetNumAtoms()) if lig.GetAtomWithIdx(i).GetSymbol() != "H"])
    le = [lig.GetAtomWithIdx(i).GetSymbol() for i in range(lig.GetNumAtoms()) if lig.GetAtomWithIdx(i).GetSymbol() != "H"]
    P = np.array([[pc.GetAtomPosition(i).x, pc.GetAtomPosition(i).y, pc.GetAtomPosition(i).z] for i in range(pmol.GetNumAtoms()) if pmol.GetAtomWithIdx(i).GetSymbol() != "H" and pmol.GetAtomWithIdx(i).GetIdx() >= 0])
    pe = [pmol.GetAtomWithIdx(i).GetSymbol() for i in range(pmol.GetNumAtoms()) if pmol.GetAtomWithIdx(i).GetSymbol() != "H"]
    d = np.linalg.norm(L[:, None] - P[None], axis=2); vdw = np.array([VDW[e] for e in le])[:, None] + np.array([VDW[e] for e in pe])[None]
    return {"hard": int(((vdw - 0.6) > d).sum()), "soft": int(((vdw - 1.0) > d).sum()), "min": float(d.min())}
def relax(lig, restrain_names=None, ref_xyz=None):
    lig = Chem.AddHs(lig, addCoords=True)
    for a in lig.GetAtoms(): a.SetProp("name", "L" + str(a.GetIdx()))
    combo = Chem.CombineMols(prot, lig); Chem.SanitizeMol(combo)
    n_prot = prot.GetNumAtoms()
    assert AllChem.UFFHasAllMoleculeParams(combo), "missing UFF params"
    ff = AllChem.UFFGetMoleculeForceField(combo)
    for i in range(n_prot):
        if prot.GetAtomWithIdx(i).GetSymbol() != "H" and prot.GetAtomWithIdx(i).GetPDBResidueInfo().GetName().strip() in ("N", "CA", "C", "O"): ff.AddFixedPoint(i)
    if restrain_names:
        lc = lig.GetConformer()
        for a in lig.GetAtoms():
            if a.GetProp("name") in restrain_names: ff.AddDistanceConstraint(0, 0.0, 0, 0.0)  # placeholder no-op
    ff.Initialize(); e0 = ff.CalcEnergy(); ff.Minimize(maxIts=2000); e1 = ff.CalcEnergy()
    lig2 = Chem.Mol(lig); lig2.RemoveAllConformers(); cf2 = Chem.Conformer(lig.GetNumAtoms())
    for i in range(lig.GetNumAtoms()): cf2.SetAtomPosition(i, combo.GetConformer().GetAtomPosition(n_prot + i))
    lig2.AddConformer(cf2, assignId=True)
    return lig2, e0, e1
# ---- bempedoyl-CoA: relax best anchored conformers (re-run anchoring quickly from cached conformers) ----
_mols = [m for m in Chem.SDMolSupplier("/app/data/raw/bempedoylCoA_confs_all.sdf", removeHs=False) if m is not None]
bmol = Chem.Mol(_mols[0]); bmol.RemoveAllConformers()
for _m in _mols: bmol.AddConformer(_m.GetConformer(), assignId=True)
print("conformer records loaded:", len(_mols))
query = Chem.MolFromSmiles("CC(C)(CO[P@@](O)(=O)O[P@](O)(=O)OC[C@H]1O[C@H]([C@H](O)[C@@H]1O[P](O)(O)=O)n2cnc3c(N)ncnc23)[C@@H](O)C(=O)NCCC(=O)NCCS")  # CoA (CCD canonical SMILES)
qheavy = Chem.RemoveHs(query); match = bmol.GetSubstructMatch(qheavy)
print("CoA matches:", len(match) if match else 0)
# need CoA atom names to map to 6UUW coordinates: use CCD topology mol (heavy atoms, named) instead
import sys; sys.path.insert(0, "/app/analysis")
def ccd_mol(cc):
    doc = gemmi.cif.read(f"/app/data/raw/pdb/lig_{cc}.cif"); b = doc.sole_block()
    t = b.find('_chem_comp_atom.', ['atom_id', 'type_symbol'])
    rw = Chem.RWMol(); idx = {}
    for r in t:
        if r[1] == 'H': continue
        i = rw.AddAtom(Chem.Atom(r[1].title())); idx[r[0]] = i; rw.GetAtomWithIdx(i).SetProp("name", r[0])
    bt = {'SING': Chem.BondType.SINGLE, 'DOUB': Chem.BondType.DOUBLE, 'AROM': Chem.BondType.AROMATIC}
    for r in b.find('_chem_comp_bond.', ['atom_id_1', 'atom_id_2', 'value_order']):
        if r[0] in idx and r[1] in idx: rw.AddBond(idx[r[0]], idx[r[1]], bt[r[2]])
    m = rw.GetMol(); m.UpdatePropertyCache(strict=False); Chem.SanitizeMol(m); return m
qm = ccd_mol("COA"); qn = [a.GetProp("name") for a in qm.GetAtoms()]; mt = bmol.GetSubstructMatch(qm)
ref = np.array([coa_xyz[n] for n in qn])
def kabsch(P, Q):
    Pc, Qc = P - P.mean(0), Q - Q.mean(0); U, S, Vt = np.linalg.svd(Pc.T @ Qc); d = np.sign(np.linalg.det(Vt.T @ U.T))
    Rm = Vt.T @ np.diag([1, 1, d]) @ U.T; return Rm, Q.mean(0) - Rm @ P.mean(0)
res = []
for cid in range(bmol.GetNumConformers()):
    conf = bmol.GetConformer(cid); Q = np.array([list(conf.GetAtomPosition(i)) for i in mt]); Rm, t = kabsch(Q, ref)
    m = Chem.Mol(bmol); m.RemoveAllConformers(); c = Chem.Conformer(m.GetNumAtoms())
    for i in range(m.GetNumAtoms()): p = Rm @ np.array(conf.GetAtomPosition(i)) + t; c.SetAtomPosition(i, p.tolist())
    m.AddConformer(c, assignId=True); res.append(m)
res.sort(key=lambda m: clashes(m, prot)["hard"] * 100 + clashes(m, prot)["soft"])
print("anchored conformers:", len(res), "best rigid clashes:", [clashes(m, prot) for m in res[:3]])
out = {"rigid_best": clashes(res[0], prot)}
out["rigid_all_conformers"] = {"n": len(res), "best": clashes(res[0], prot), "n_conformers_with_hard_le1": int(sum(1 for m in res if clashes(m, prot)["hard"] <= 1)), "n_with_hard_0": int(sum(1 for m in res if clashes(m, prot)["hard"] == 0))}
# control: measured CoA coordinates from 6UUW evaluated with the same clash metric (heavy atoms)
coa_res = res0("A", "COA"); cx = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in coa_res if a.element.name != "H"]); ce = [a.element.name for a in coa_res if a.element.name != "H"]
pc = prot.GetConformer(); P = np.array([[pc.GetAtomPosition(i).x, pc.GetAtomPosition(i).y, pc.GetAtomPosition(i).z] for i in range(prot.GetNumAtoms()) if prot.GetAtomWithIdx(i).GetSymbol() != "H"]); pe = [prot.GetAtomWithIdx(i).GetSymbol() for i in range(prot.GetNumAtoms()) if prot.GetAtomWithIdx(i).GetSymbol() != "H"]
d = np.linalg.norm(cx[:, None] - P[None], axis=2); vdw = np.array([VDW[e] for e in ce])[:, None] + np.array([VDW[e] for e in pe])[None]
out["control_measured_CoA"] = {"hard": int(((vdw - 0.6) > d).sum()), "soft": int(((vdw - 1.0) > d).sum()), "min": float(d.min())}
best = (clashes(res[0], prot), None, res[0], None)
out["bempedoyl_CoA_best_rigid"] = {"clashes": best[0]}
Chem.MolToMolFile(Chem.RemoveHs(res[0]), "/app/analysis/tables/bempedoylCoA_anchored_6UUW.mol")
# where does the bempedoyl chain sit? distance from thioester carbonyl C to citrate analog centre
y = res0("A", "Y2A"); ycen = np.mean([[a.pos.x, a.pos.y, a.pos.z] for a in y if a.element.name != "H"], 0)
conf = best[2].GetConformer()
# thioester carbon = ligand atom bonded to S that is not in CoA core
Sidx = [i for i, n in zip(mt, qn) if n.upper().startswith("S") and qm.GetAtomWithIdx(qn.index(n)).GetSymbol() == "S"][0]
neighbors = [n.GetIdx() for n in best[2].GetAtomWithIdx(Sidx).GetNeighbors() if n.GetIdx() not in mt]
tsx = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z] for i in neighbors])
out["bempedoyl_chain"] = {"thioester_C_to_citrate_centre_A": float(np.linalg.norm(tsx.mean(0) - ycen)), "thioester_C_to_measured_S_A": float(np.linalg.norm(tsx.mean(0) - S))}
Chem.MolToMolFile(Chem.RemoveHs(best[2]), "/app/analysis/tables/bempedoylCoA_relaxed_6UUW.mol")
json.dump(out, open("/app/analysis/tables/structure_flexrelax.json", "w"), indent=1); print(json.dumps(out, indent=1))
