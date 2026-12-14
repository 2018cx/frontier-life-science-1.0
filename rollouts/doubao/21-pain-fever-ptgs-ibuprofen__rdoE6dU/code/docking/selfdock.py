import numpy as np
from scipy.optimize import linear_sum_assignment
from rdkit import Chem
from rdkit.Chem import AllChem
from Bio.PDB import PDBParser
p=PDBParser(QUIET=True)
ref=Chem.MolFromMolFile("data/ibuprofen_3d.sdf", removeHs=False)
ref=Chem.AddHs(ref)
AllChem.EmbedMolecule(ref) if ref.GetNumConformers()==0 else None

def crystal_coords(pdb):
    m=next(p.get_structure(pdb,f"structures/{pdb}.pdb").get_models())
    r=next(x for x in m["A"].get_residues() if x.get_resname()=="IBP")
    return [(a.element,a.get_coord()) for a in r.get_atoms() if a.element!="H"]

for pdb in ["1EQG","4PH9","4RS0","8ET0"]:
    cr=crystal_coords(pdb)
    heavy=[a for a in ref.GetAtoms() if a.GetSymbol()!="H"]
    C=np.array([ref.GetConformer().GetAtomPosition(a.GetIdx()) for a in heavy])
    R=np.array([c for e,c in cr])
    cost=np.full((len(C),len(R)),1e6)
    for i,a in enumerate(heavy):
        for j,(e,_) in enumerate(cr):
            if a.GetSymbol()==e: cost[i,j]=np.linalg.norm(C[i]-R[j])
    ri,ci=linear_sum_assignment(cost)
    # Kabsch align ref heavy onto crystal
    A=C[ri]; B=R[ci]
    Ac=A-A.mean(0); Bc=B-B.mean(0)
    U,S,Vt=np.linalg.svd(Ac.T@Bc)
    D=np.diag([1,1,np.sign(np.linalg.det(Vt.T@U.T))]); Q=U@D@Vt
    conf=ref.GetConformer()
    allxyz=np.array([conf.GetAtomPosition(i) for i in range(ref.GetNumAtoms())])
    moved=((Q@(allxyz-allxyz.mean(0)).T).T)+B.mean(0)
    mb=Chem.Mol(ref); mb.RemoveAllConformers()
    cw=Chem.Conformer(mb.GetNumAtoms())
    for i,xyz in enumerate(moved): cw.SetAtomPosition(i,[float(v) for v in xyz])
    mb.AddConformer(cw)
    Chem.MolToMolFile(mb,f"docking/inputs/ibp_crystal_{pdb}.sdf")
    print("wrote",pdb)
