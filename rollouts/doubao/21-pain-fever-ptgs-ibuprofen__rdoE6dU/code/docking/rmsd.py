import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.spatial.transform import Rotation
from Bio.PDB import PDBParser
p=PDBParser(QUIET=True)

def crystal_ibp(pdb,ch="A"):
    m=next(p.get_structure(pdb,f"structures/{pdb}.pdb").get_models())
    r=next(x for x in m[ch].get_residues() if x.get_resname()=="IBP")
    return [(a.element,a.get_coord()) for a in r.get_atoms() if a.element!="H"]

def docked_heavy(path):
    out=[]
    for line in open(path):
        if line.startswith("ENDMDL"): break
        if line.startswith(("ATOM","HETATM")):
            elem=line[76:79].strip()
            if elem.startswith("H"): continue
            xyz=np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])])
            out.append((elem[0],xyz))
    return out

def kabsch(ref,mob):
    rc=ref-ref.mean(0); mc=mob-mob.mean(0)
    U,S,Vt=np.linalg.svd(mc.T@rc)
    D=np.diag([1,1,np.sign(np.linalg.det(Vt.T@U.T))])
    R=Vt.T@D@U.T
    return np.sqrt(((((R@mc.T).T)-rc)**2).sum(1).mean())

def best_rmsd(crystal,docked):
    ref=np.array([c for e,c in crystal]); ref_e=[e for e,c in crystal]
    mob0=np.array([c for e,c in docked]); mob_e=[e for e,c in docked]
    def assign(coords):
        cost=np.full((len(ref),len(mob0)),1e6)
        for i,e1 in enumerate(ref_e):
            for j,e2 in enumerate(mob_e):
                if e1==e2: cost[i,j]=np.linalg.norm(ref[i]-coords[j])
        return linear_sum_assignment(cost)[1]
    ci=assign(mob0); rmsd=kabsch(ref,mob0[ci])
    for _ in range(6):
        R=Rotation.align_vectors(ref-ref.mean(0),(mob0[ci]-mob0[ci].mean(0)))[0]
        aligned=R.apply(mob0[ci]-mob0[ci].mean(0))+ref.mean(0)
        ci2=assign(aligned)
        new=kabsch(ref,mob0[ci2]); ci=ci2
        if abs(new-rmsd)<1e-4: rmsd=new; break
        rmsd=new
    return rmsd

if __name__=="__main__":
    import json
    res={}
    for pdb in ["1EQG","4PH9","4RS0","8ET0"]:
        cr=crystal_ibp(pdb); dk=docked_heavy(f"docking/redock_{pdb}.pdbqt")
        r=best_rmsd(cr,dk)
        res[pdb]={"rmsd_heavy_A":round(float(r),3),"n_crystal":len(cr),"n_docked":len(dk)}
        print(pdb,res[pdb])
    json.dump(res,open("results/redock_rmsd.json","w"),indent=1)
