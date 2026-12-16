"""Symmetry-aware heavy-atom RMSD between the top Vina pose and the deposited 8ZML ligand pose."""
import sys, numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolAlign
def heavy_from_pdbqt(path, first_model=True):
    m = Chem.RWMol(); xyz = []; seen = {}
    lines = open(path).read().split("MODEL")
    block = lines[1] if len(lines) > 1 else lines[0]
    for l in block.splitlines():
        if l.startswith(("ATOM", "HETATM")):
            name = l[12:16].strip(); t_ = l[77:79].strip(); el = {"A": "C", "NA": "N", "OA": "O", "HD": "H", "SA": "S"}.get(t_, t_[:1] or name[0])
            if el == "H" or name.startswith("H"):
                continue
            pos = np.array(list(map(float, l[30:54].split())))
            key = name
            if key in seen:
                seen[key] += 1; key = f"{name}{seen[name]}"
            else:
                seen[key] = 0
            m.AddAtom(Chem.Atom(el)); m.GetAtomWithIdx(m.GetNumAtoms() - 1).SetProp("name", key)
            xyz.append(pos)
    conf = Chem.Conformer(len(xyz))
    for i, p in enumerate(xyz):
        conf.SetAtomPosition(i, p.tolist())
    m.AddConformer(conf, assignId=True)
    mol = m.GetMol()
    # bonds by distance
    d = np.array(xyz)
    for i in range(len(xyz)):
        for j in range(i + 1, len(xyz)):
            if np.linalg.norm(d[i] - d[j]) < 1.85:
                m.AddBond(i, j, Chem.BondType.SINGLE)
    mol = m.GetMol(); Chem.SanitizeMol(mol, catchErrors=True)
    return mol
ref = heavy_from_pdbqt(sys.argv[1]); pose = heavy_from_pdbqt(sys.argv[2])
print("heavy atoms", ref.GetNumAtoms(), pose.GetNumAtoms())
names_r = [a.GetProp("name") for a in ref.GetAtoms()]; names_p = [a.GetProp("name") for a in pose.GetAtoms()]
print("same atom names:", sorted(names_r) == sorted(names_p))
best = rdMolAlign.GetBestRMS(pose, ref)
# name-matched (exact correspondence) RMSD
match = pose.GetSubstructMatch(ref, useChirality=False)
print("BestRMS (symmetry-aware) heavy-atom RMSD = %.2f A" % best)
# hinge-carbonyl check: ligand O distance to Cys108 N in receptor pdbqt
recN = [np.array(list(map(float, l[30:54].split()))) for l in open(sys.argv[3]) if l.startswith("ATOM") and l[12:16].strip() == "N" and l[17:20] == "CYS" and int(l[22:26]) == 108]
o = [np.array(list(map(float, l[30:54].split()))) for l in open(sys.argv[2]).read().split("MODEL")[1].splitlines() if l.startswith(("ATOM","HETATM")) and l[77] == "O"]
print("min distance pose O -> Cys108 N: %.2f A" % min(np.linalg.norm(x - recN[0]) for x in o))
