import sys, gzip
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

def ad4_type(atom, mol):
    sym=atom.GetSymbol()
    if sym=="H":
        nbr=atom.GetNeighbors()[0]
        return "HD" if nbr.GetSymbol() in ("N","O","S") else "H"
    if sym=="C":
        return "A" if atom.GetIsAromatic() else "C"
    if sym=="O":
        return "OA"
    if sym=="N":
        return "N" if atom.GetTotalNumHs()>0 else "NA"
    if sym=="S":
        return "SA"
    return sym.upper()

def make(in_pdb, out_pdbqt):
    mol=Chem.MolFromPDBFile(in_pdb, removeHs=False, sanitize=False, proximityBonding=True)
    Chem.AssignAtomChiralTagsFromStructure(mol)
    Chem.SanitizeMol(mol, catchErrors=True)
    mol=Chem.AddHs(mol, addCoords=True)
    AllChem.ComputeGasteigerCharges(mol, 12, False)
    conf=mol.GetConformer()
    lines=[]
    for i,a in enumerate(mol.GetAtoms(),1):
        if a.GetSymbol()=="H" and ad4_type(a,mol)=="H":
            pass  # keep all H anyway for vina; but skip nonpolar to reduce noise? keep all
        ri=a.GetPDBResidueInfo()
        x,y,z=conf.GetAtomPosition(a.GetIdx())
        chg=float(a.GetProp("_GasteigerCharge"))
        if not np.isfinite(chg): chg=0.0
        nm=(ri.GetName().strip() if ri else a.GetSymbol())[:4].ljust(4)
        rn=(ri.GetResidueName().strip() if ri else "UNK")[:3]
        ch=(ri.GetChainId().strip() if ri else "A") or "A"
        num=ri.GetResidueNumber() if ri else 1
        t=ad4_type(a,mol)
        line=f"ATOM  {i:>5} {nm} {rn:>3} {ch}{num:>4}    {x:8.3f}{y:8.3f}{z:8.3f}{1.00:6.2f}{chg:6.3f}"
        lines.append(line.ljust(77)+t)
    lines.append("TER"+" "*74)
    open(out_pdbqt,"w").write("\n".join(lines)+"\n")
    print("wrote",out_pdbqt,"atoms",len(lines)-1)

if __name__=="__main__":
    make(sys.argv[1], sys.argv[2])
