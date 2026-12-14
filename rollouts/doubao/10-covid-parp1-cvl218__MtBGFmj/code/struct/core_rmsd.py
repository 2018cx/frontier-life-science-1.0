import glob, subprocess
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdFMCS

def to_mol(p):
    s=p[:-6]+'.sdf'
    subprocess.run(['/app/analysis/env/bin/obabel',p,'-O',s],capture_output=True)
    return Chem.MolFromMolFile(s,removeHs=True)

def kabsch(rm,ri,pm,pi):
    ca=rm.GetConformer(); cb=pm.GetConformer()
    A=np.array([ca.GetAtomPosition(i) for i in ri],dtype=float)
    B=np.array([cb.GetAtomPosition(i) for i in pi],dtype=float)
    Ac=A-A.mean(0); Bc=B-B.mean(0)
    U,S,Vt=np.linalg.svd(Bc.T@Ac); R=Vt.T@U.T
    if np.linalg.det(R)<0:
        Vt[-1]*=-1; R=Vt.T@U.T
    Bfit=(R@Bc.T).T+A.mean(0)
    diff=Bfit-Ac
    return float(np.sqrt(np.mean(np.sum(diff*diff,axis=1))))

def min_core_rmsd(ref,probe,query):
    mr=ref.GetSubstructMatches(query); mp=probe.GetSubstructMatches(query)
    best=1e9
    for ir in mr:
        for ip in mp:
            if len(ir)==len(ip):
                v=kabsch(ref,list(ir),probe,list(ip))
                best=min(best,v)
    return best

kyp_m=Chem.MolFromMolFile('KYP_native_nogen.sdf',removeHs=True)
cvl0=Chem.MolFromMolFile('cid71488522_3d.sdf'.replace('_3d','_3d'),removeHs=True)
r=rdFMCS.FindMCS([kyp_m,cvl0],timeout=30,atomCompare=rdFMCS.AtomCompare.CompareElements,
                 bondCompare=rdFMCS.BondCompare.CompareAny,ringMatchesRingOnly=True,matchValences=False)
q=Chem.MolFromSmarts(r.smartsString)
print('MCS core atoms:',r.numAtoms)
print('Docked CVL218 vs KYP crystal (minimum over match combinations):')
for j in sorted(glob.glob('dock_run2/6NRH__CVL218__seed*.pdbqt')):
    print(' ',j.split('/')[-1],'core RMSD=%.2f A'%min_core_rmsd(kyp_m,to_mol(j),q))
print('Redocked KYP vs crystal (whole molecule):')
kt=kyp_m
qi=Chem.MolFromSmarts(Chem.MolToSmarts(kt))
for j in sorted(glob.glob('dock_run2/6NRH__KYPref__seed*.pdbqt')):
    m=to_mol(j); m=AllChem.AssignBondOrdersFromTemplate(kt,m)
    print(' ',j.split('/')[-1],'full RMSD=%.2f A'%min_core_rmsd(kt,m,qi))
