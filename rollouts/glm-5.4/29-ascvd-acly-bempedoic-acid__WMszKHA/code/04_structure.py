"""Link 2 (structure): what do public human ACLY structures establish about ligand pockets, and can
bempedoyl-CoA (the CoA conjugate of bempedoic acid) be anchored in the measured CoA pocket?
Receptors: 6UUW (cryo-EM 2.85 A, E599Q ACLY + Mg.ADP + CoA + citrate analog Y2A), 9R90 (cryo-EM 3.25 A,
ACLY + Mg.ADP + ADP-moiety of an acyl-CoA inhibitor), 6HXM (X-ray 1.30 A citryl-CoA lyase module + CoA + citrate),
6O0H (cryo-EM 3.67 A, ACLY + NDI-091143), 9T5S (X-ray 1.74 A PPARalpha + bempedoic acid).
Ligands: chemical component dictionary (CCD) topology + modelled coordinates; bempedoyl-CoA from PubChem CID 71462327.
All modelling here is PREDICTION level: no scoring function is calibrated against measured binding.
"""
import gemmi, numpy as np, json, pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, rdFreeSASA
from scipy.spatial.transform import Rotation
def ccd_mol(cc):
    doc = gemmi.cif.read(f"/app/data/raw/pdb/lig_{cc}.cif"); b = doc.sole_block()
    t = b.find('_chem_comp_atom.', ['atom_id', 'type_symbol', 'pdbx_model_Cartn_x_ideal', 'pdbx_model_Cartn_y_ideal', 'pdbx_model_Cartn_z_ideal'])
    rw = Chem.RWMol(); idx = {}; heavy = []
    for r in t:
        if r[1] == 'H': continue
        a = Chem.Atom(r[1].title()); i = rw.AddAtom(a); idx[r[0]] = i; rw.GetAtomWithIdx(i).SetProp("name", r[0])
    bt = {'SING': Chem.BondType.SINGLE, 'DOUB': Chem.BondType.DOUBLE, 'TRIP': Chem.BondType.TRIPLE, 'AROM': Chem.BondType.AROMATIC}
    for r in b.find('_chem_comp_bond.', ['atom_id_1', 'atom_id_2', 'value_order']):
        if r[0] in idx and r[1] in idx: rw.AddBond(idx[r[0]], idx[r[1]], bt[r[2]])
    m = rw.GetMol(); m.UpdatePropertyCache(strict=False); Chem.SanitizeMol(m)
    return m, {r[0]: np.array([float(r[2]), float(r[3]), float(r[4])]) for r in t if r[1] != 'H'}
def res_coords(st, chain, resname):
    for c in st[0]:
        if c.name != chain: continue
        for r in c:
            if r.name == resname:
                return {a.name: np.array([a.pos.x, a.pos.y, a.pos.z]) for a in r}, r
    raise KeyError(resname)
def mol_with_coords(m, coords):
    m = Chem.AddHs(m); conf = Chem.Conformer(m.GetNumAtoms()); found = 0
    for a in m.GetAtoms():
        n = a.GetProp("name") if a.HasProp("name") else None
        if n in coords: conf.SetAtomPosition(a.GetIdx(), coords[n].tolist()); found += 1
        elif n in IDEAL.get("cur", {}): conf.SetAtomPosition(a.GetIdx(), IDEAL["cur"][n].tolist())
    m.AddConformer(conf, assignId=True); return m, found
def prot_atoms(st, chains, center, radius=10.0):
    out = []
    for c in st[0]:
        if c.name not in chains: continue
        for r in c:
            if not gemmi.find_tabulated_residue(r.name).is_amino_acid(): continue
            for a in r:
                el = a.element.name.title()
                if el == 'H': continue
                if np.linalg.norm(np.array([a.pos.x, a.pos.y, a.pos.z]) - center) < radius:
                    out.append((np.array([a.pos.x, a.pos.y, a.pos.z]), el, f"{r.name}{r.seqid.num}", a.name))
    return out
VDW = {'C': 1.70, 'N': 1.55, 'O': 1.52, 'P': 1.80, 'S': 1.80, 'F': 1.47, 'Cl': 1.75, 'Br': 1.85, 'Mg': 1.73, 'B': 1.92}
def res_xyz_el(r):
    xyz = []; el = []
    for a in r:
        if a.element.name == 'H': continue
        xyz.append([a.pos.x, a.pos.y, a.pos.z]); el.append(a.element.name)
    return np.array(xyz), el
def contacts(lig_xyz, lig_el, prot, cutoff=4.0):
    P = np.array([p[0] for p in prot]); res = np.array([f"{p[2]}" for p in prot]); names = np.array([p[3] for p in prot]); pel = np.array([p[1] for p in prot])
    d = np.linalg.norm(lig_xyz[:, None, :] - P[None, :, :], axis=2)
    close = d < cutoff
    residues = sorted(set(res[close.any(0)]), key=lambda s: (s[-3:].isdigit(), s))
    # steric clashes: heavy-heavy distance shorter than sum of vdW radii - 1.0 A (soft), or -0.6 (hard)
    vdw_pairs = np.array([VDW[e] for e in lig_el])[:, None] + np.array([VDW.get(e, 1.7) for e in pel])[None, :]
    soft = int(((vdw_pairs - 1.0) > d).sum()); hard = int(((vdw_pairs - 0.6) > d).sum())
    hb = 0
    DON = {"N", "NE", "NH1", "NH2", "ND1", "ND2", "NE1", "NE2", "NZ", "OG", "OG1", "OH", "SG"}
    ACC = {"O", "OD1", "OD2", "OE1", "OE2", "OG", "OG1", "OH", "ND1", "NE2", "SD", "OXT"}
    for i in range(lig_xyz.shape[0]):
        for j in np.where(close[i])[0]:
            if (names[j] in DON and lig_el[i] in ("O", "N")) or (names[j] in ACC and lig_el[i] in ("N", "O")): hb += 1
    return {"pocket_residues": residues, "n_residues_within_4A": len(residues), "soft_overlaps": soft, "hard_clashes": hard, "polar_contacts": hb, "min_dist": float(d.min())}
def kabsch(P, Q):
    Pc, Qc = P - P.mean(0), Q - Q.mean(0); H = Pc.T @ Qc; U, S, Vt = np.linalg.svd(H); d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d]); Rm = Vt.T @ D @ U.T; return Rm, Q.mean(0) - Rm @ P.mean(0)
def apply(m, Rm, t):
    conf = m.GetConformer()
    for i in range(m.GetNumAtoms()):
        p = np.array(conf.GetAtomPosition(i)); q = Rm @ p + t; conf.SetAtomPosition(i, q.tolist())
out = {}
IDEAL = {}
# ---------- receptors / pockets ----------
stU = gemmi.read_structure("/app/data/raw/pdb/6UUW.cif"); stU.setup_entities()
stR = gemmi.read_structure("/app/data/raw/pdb/9R90.cif"); stR.setup_entities()
stH = gemmi.read_structure("/app/data/raw/pdb/6HXM.cif"); stH.setup_entities()
stB = gemmi.read_structure("/app/data/raw/pdb/6O0H.cif"); stB.setup_entities()
stP = gemmi.read_structure("/app/data/raw/pdb/9T5S.cif"); stP.setup_entities()
for cc in ["COA", "FLC", "ADP", "LBG", "W1K", "Y2A"]:
    m, ideal = ccd_mol(cc); IDEAL[cc] = (m, ideal)
# CoA pocket (6UUW chain A)
coaU, _ = res_coords(stU, "A", "COA"); cU = np.mean(list(coaU.values()), 0)
protU = prot_atoms(stU, ["A", "B", "C", "D"], cU, 10.0)
out["CoA_6UUW_chainA"] = contacts(*res_xyz_el(res_coords(stU, "A", "COA")[1]), protU)
# citrate pocket (6UUW chain A: Y2A = phospho-citrate mimic; 6HXM: FLC citrate)
yU, _ = res_coords(stU, "A", "Y2A"); cy = np.mean(list(yU.values()), 0); protY = prot_atoms(stU, ["A", "B", "C", "D"], cy, 10.0)
out["Y2A(citrate-analog)_6UUW_chainA"] = contacts(*res_xyz_el(res_coords(stU, "A", "Y2A")[1]), protY)
flH, _ = res_coords(stH, "A", "FLC"); cf = np.mean(list(flH.values()), 0); protF = prot_atoms(stH, ["A", "B"], cf, 10.0)
out["FLC(citrate)_6HXM_chainA"] = contacts(*res_xyz_el(res_coords(stH, "A", "FLC")[1]), protF)
# NDI-091143 pocket (6O0H chain A)
lbB, _ = res_coords(stB, "A", "LBG"); cl = np.mean(list(lbB.values()), 0); protL = prot_atoms(stB, ["A", "B", "C", "D"], cl, 10.0)
out["NDI-091143_6O0H_chainA"] = contacts(*res_xyz_el(res_coords(stB, "A", "LBG")[1]), protL)
# bempedoic acid on PPARalpha (9T5S chain A)
beP, _ = res_coords(stP, "A", "A1JTY"); cb = np.mean(list(beP.values()), 0); protP = prot_atoms(stP, ["A"], cb, 10.0)
out["bempedoic_acid_9T5S_PPARalpha"] = contacts(*res_xyz_el(res_coords(stP, "A", "A1JTY")[1]), protP)
# pocket overlap: CoA pocket vs citrate pocket vs NDI-091143 pocket
sCoA = set(out["CoA_6UUW_chainA"]["pocket_residues"]); sY = set(out["Y2A(citrate-analog)_6UUW_chainA"]["pocket_residues"]); sL = set(out["NDI-091143_6O0H_chainA"]["pocket_residues"])
out["pocket_overlap"] = {"CoA_and_citrate_shared": len(sCoA & sY), "citrate_and_NDI091143_shared": len(sY & sL), "NDI091143_residues": len(sL), "citrate_residues": len(sY), "CoA_residues": len(sCoA)}
out["CoA_pose_consistency_6UUW_vs_6HXM"] = {"note": "not interpretable: 6HXM contains only the citryl-CoA lyase module, so full-length superposition is invalid; removed"}
# ---------- model bempedoyl-CoA anchored on the measured CoA (prediction) ----------
bmol = Chem.AddHs(Chem.MolFromSmiles(json.load(open("/app/data/raw/bempedoyl_CoA_props.json"))["PropertyTable"]["Properties"][0]["SMILES"]))
import os
CF = "/app/data/raw/bempedoylCoA_confs_all.sdf"
if os.path.exists(CF):
    _mols = [m for m in Chem.SDMolSupplier(CF, removeHs=False) if m is not None]
    bmol = Chem.Mol(_mols[0]); bmol.RemoveAllConformers()
    for _m in _mols: bmol.AddConformer(_m.GetConformer(), assignId=True)
    cids = list(range(bmol.GetNumConformers()))
else:
    ps = AllChem.ETKDGv3(); ps.pruneRmsThresh = 0.5; ps.numThreads = 4; ps.randomSeed = 7
    cids = AllChem.EmbedMultipleConfs(bmol, 300, ps); AllChem.MMFFOptimizeMoleculeConfs(bmol, maxIters=500)
    w = Chem.SDWriter(CF)
    for c_ in cids: w.write(bmol, confId=c_)
    w.close()
print("bempedoyl-CoA conformers:", len(cids), "formula", Chem.rdMolDescriptors.CalcMolFormula(bmol))
query = IDEAL["COA"][0]  # heavy atoms of CoA (from CCD topology)
matches = bmol.GetSubstructMatches(query)
print("CoA substructure matches in bempedoyl-CoA:", len(matches))
ref = {a.GetProp("name"): coaU[a.GetProp("name")] for a in query.GetAtoms() if a.HasProp("name") and a.GetProp("name") in coaU}
qnames = [a.GetProp("name") for a in query.GetAtoms()]
P = np.array([ref[n] for n in qnames if n in ref])
res = []
for cid in cids:
    conf = bmol.GetConformer(cid)
    for mt in matches[:1]:
        Q = np.array([list(conf.GetAtomPosition(i)) for i, n in zip(mt, qnames) if n in ref])
        Rm, t = kabsch(Q, P)
        xyz = np.array([Rm @ np.array(conf.GetAtomPosition(i)) + t for i in range(bmol.GetNumAtoms())]); el = [a.GetSymbol() for a in bmol.GetAtoms()]
        heavy = [i for i, a in enumerate(bmol.GetAtoms()) if a.GetSymbol() != "H"]
        c = contacts(xyz[heavy], [el[i] for i in heavy], protU)
        res.append((c["hard_clashes"], c["soft_overlaps"], c["polar_contacts"], c["min_dist"], cid))
res.sort(); print("best 5 anchored conformers (hard, soft, polar, mindist, conf):", res[:5])
best = res[0]; conf = bmol.GetConformer(best[-1]); mt = matches[0]
Q = np.array([list(conf.GetAtomPosition(i)) for i, n in zip(mt, qnames) if n in ref]); Rm, t = kabsch(Q, P)
xyz = np.array([Rm @ np.array(conf.GetAtomPosition(i)) + t for i in range(bmol.GetNumAtoms())])
# write model
molm = Chem.Mol(bmol); c2 = Chem.Conformer(molm.GetNumAtoms())
for i in range(molm.GetNumAtoms()): c2.SetAtomPosition(i, xyz[i].tolist())
molm.RemoveAllConformers(); molm.AddConformer(c2, assignId=True); Chem.MolToMolFile(molm, "/app/analysis/tables/bempedoylCoA_anchored_in_6UUW_CoA_site.mol")
heavy = [i for i, a in enumerate(bmol.GetAtoms()) if a.GetSymbol() != "H"]
out["bempedoyl_CoA_anchored_6UUW"] = contacts(xyz[heavy], [a.GetSymbol() for a in bmol.GetAtoms() if a.GetSymbol() != "H"], protU)
# CoA-moiety RMSD of the model vs measured CoA
out["bempedoyl_CoA_anchored_6UUW"]["CoA_moiety_rmsd_vs_6UUW_CoA_A"] = float(np.sqrt(((xyz[list(mt)] - np.array([coaU[n] for n in qnames])) ** 2).sum(1).mean()))
out["bempedoyl_CoA_anchored_6UUW"]["note"] = "steric/contact model only; no affinity or docking score is computed"
json.dump(out, open("/app/analysis/tables/structure_pockets.json", "w"), indent=1, default=str)
for k, v in out.items():
    if isinstance(v, dict):
        print(k, {kk: vv for kk, vv in v.items() if kk != "pocket_residues"}); print("   residues:", v.get("pocket_residues"))
    else: print(k, v)
