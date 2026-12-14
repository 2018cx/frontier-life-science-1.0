import glob, csv
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdFMCS

def kabsch(rm, ri, pm, pi):
    ca, cb = rm.GetConformer(), pm.GetConformer()
    A = np.array([ca.GetAtomPosition(i) for i in ri], float)
    B = np.array([cb.GetAtomPosition(i) for i in pi], float)
    Ac, Bc = A-A.mean(0), B-B.mean(0)
    U, S, Vt = np.linalg.svd(Bc.T @ Ac)
    D = np.eye(3); D[2, 2] = np.sign(np.linalg.det(Vt.T @ U.T))  # force proper rotation
    R = Vt.T @ D @ U.T
    return float(np.sqrt(np.mean(np.sum((Bc @ R - Ac)**2, axis=1))))

def min_rmsd(ref, probe, q):
    return min(kabsch(ref, ir, probe, ip)
               for ir in ref.GetSubstructMatches(q)
               for ip in probe.GetSubstructMatches(q) if len(ir) == len(ip))

kyp = Chem.MolFromMolFile('KYP_ref_crystal.sdf', removeHs=True)
cvl0 = Chem.MolFromMolFile('cid71488522_3d.sdf', removeHs=True)
mcs = rdFMCS.FindMCS([kyp, cvl0], timeout=30,
                     atomCompare=rdFMCS.AtomCompare.CompareElements,
                     bondCompare=rdFMCS.BondCompare.CompareAny,
                     ringMatchesRingOnly=True, matchValences=False)
q_core = Chem.MolFromSmarts(mcs.smartsString)
q_full = Chem.MolFromSmarts(Chem.MolToSmarts(kyp))
rows = []
for f in sorted(glob.glob('sdf_poses/*.sdf')):
    name = f.split('/')[-1].replace('.sdf', '')
    m0 = Chem.MolFromMolFile(f, removeHs=True)
    if 'CVL218' in name:
        rows.append((name, '12atom_core_vs_KYP_crystal', round(min_rmsd(kyp, m0, q_core), 2)))
    else:
        m = AllChem.AssignBondOrdersFromTemplate(kyp, m0)
        rows.append((name, 'full34_vs_KYP_crystal', round(min_rmsd(kyp, m, q_full), 2)))
        rows.append((name, '12atom_core_vs_KYP_crystal', round(min_rmsd(kyp, m, q_core), 2)))
with open('out_scaffold_rmsd.csv', 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['job', 'metric', 'RMSD_A']); w.writerows(rows)
for r in rows: print(r)

def pdbqt_heavy(path):
    out, on = [], True
    for line in open(path).read().splitlines():
        if line.startswith('MODEL'): on = line.strip().endswith('1'); continue
        if line.startswith('ENDMDL'): on = False; continue
        if line.startswith(('ATOM', 'HETATM')) and on and line[77:79].strip() not in ('H', 'HD', 'HS'):
            out.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.array(out)

def redock_rmsd(ref, dock):
    X, Y = pdbqt_heavy(ref), pdbqt_heavy(dock)
    Xc, Yc = X-X.mean(0), Y-Y.mean(0)
    U, S, Vt = np.linalg.svd(Yc.T @ Xc)
    D = np.eye(3); D[2, 2] = np.sign(np.linalg.det(Vt.T @ U.T)); R = Vt.T @ D @ U.T
    return float(np.sqrt(np.mean(np.sum((Yc @ R - Xc)**2, axis=1))))
print('\nRPB redock (6VKK):')
for f in sorted(glob.glob('dock_run2/6VKKmk__RPB__seed*.pdbqt')):
    print(' ', f.split('/')[-1], round(redock_rmsd('RPB.pdbqt', f), 2), 'A')
print('KYP redock (6NRH), whole-molecule PDBQT order:')
for f in sorted(glob.glob('dock_run2/6NRH__KYPref__seed*.pdbqt')):
    print(' ', f.split('/')[-1], round(redock_rmsd('KYP_ref.pdbqt', f), 2), 'A')
