import glob, subprocess
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdFMCS

def model1_xyz(pdbqt):
    xs=[]; on=False
    for line in open(pdbqt):
        if line.startswith('MODEL'): on=line.strip().endswith('1'); continue
        if line.startswith('ENDMDL') and on: break
        if line.startswith(('ATOM','HETATM')) and on:
            t=line[77:79].strip()
            if t in ('H','HD','HS'): continue
            xs.append([float(line[30:38]),float(line[38:46]),float(line[46:54])])
    return np.array(xs)

def mol_with_pdbqt_coords(pdbqt):
    sdf=pdbqt[:-6]+'.sdf'
    subprocess.run(['/app/analysis/env/bin/obabel',pdbqt,'-O',sdf],capture_output=True)
    m=Chem.MolFromMolFile(sdf,removeHs=True)
    xyz=model1_xyz(pdbqt)
    assert m.GetNumAtoms()==len(xyz),(m.GetNumAtoms(),len(xyz))
    conf=Chem.Conformer(m.GetNumAtoms())
    for i,p in enumerate(xyz): conf.SetAtomPosition(i,Chem.rdGeometry.Point3D(float(p[0]),float(p[1]),float(p[2])))
    m.RemoveAllConformers(); m.AddConformer(conf)
    return m

def kabsch(rm,ri,pm,pi):
    ca=rm.GetConformer(); cb=pm.GetConformer()
    A=np.array([ca.GetAtomPosition(i) for i in ri],dtype=float)
    B=np.array([cb.GetAtomPosition(i) for i in pi],dtype=float)
    Ac=A-A.mean(0); Bc=B-B.mean(0)
    U,S,Vt=np.linalg.svd(Bc.T@Ac); R=Vt.T@U.T
    if np.linalg.det(R)<0: Vt[-1]*=-1; R=Vt.T@U.T
    diff=(R@Bc.T).T+A.mean(0)-Ac
    return float(np.sqrt(np.mean(np.sum(diff*diff,axis=1))))

def min_rmsd(ref,probe,query):
    mr=ref.GetSubstructMatches(query); mp=probe.GetSubstructMatches(query)
    return min(kabsch(ref,ir,probe,ip) for ir in mr for ip in mp if len(ir)==len(ip))

kyp=Chem.MolFromMolFile('KYP_native_nogen.sdf',removeHs=True)
cvl0=Chem.MolFromMolFile('cid71488522_3d.sdf',removeHs=True)
r=rdFMCS.FindMCS([kyp,cvl0],timeout=30,atomCompare=rdFMCS.AtomCompare.CompareElements,
                 bondCompare=rdFMCS.BondCompare.CompareAny,ringMatchesRingOnly=True,matchValences=False)
q=Chem.MolFromSmarts(r.smartsString)
print('MCS core atoms:',r.numAtoms)
print('Docked CVL218 vs KYP crystal, 12-atom scaffold RMSD:')
for j in sorted(glob.glob('dock_run2/6NRH__CVL218__seed*.pdbqt')):
    print(' ',j.split('/')[-1],'%.2f A'%min_rmsd(kyp,mol_with_pdbqt_coords(j),q))
kt=kyp
qfull=Chem.MolFromSmarts(Chem.MolToSmarts(kt))
print('Redocked KYP vs KYP crystal, full heavy-atom RMSD:')
for j in sorted(glob.glob('dock_run2/6NRH__KYPref__seed*.pdbqt')):
    m=mol_with_pdbqt_coords(j); m=AllChem.AssignBondOrdersFromTemplate(kt,m)
    print(' ',j.split('/')[-1],'%.2f A'%min_rmsd(kt,m,qfull))
