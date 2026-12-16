"""Post-processing: (i) re-docking accuracy - heavy-atom RMSD between the top pose and the crystal pose;
(ii) contact fingerprint of the top pose (receptor heavy atoms within 4 A) and hinge hydrogen bonds."""
import json, gzip, sys, os, numpy as np, pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign
from meeko import RDKitMolCreate, PDBQTMolecule
D = '/app/data/raw/dock'
recs = json.load(open(f'{D}/rec/boxes.json')); ligs = json.load(open(f'{D}/lig/ligands.json'))
def crystal_mol(pdb, code, chain, smiles):
    block = ''.join(l for l in open(pdb) if l.startswith('HETATM') and l[17:20].strip() == code and l[21] == chain)
    m = Chem.MolFromPDBBlock(block, removeHs=False, proximityBonding=True)
    ref = Chem.MolFromSmiles(smiles)
    m = AllChem.AssignBondOrdersFromTemplate(ref, Chem.RemoveHs(m))
    return m
def docked_mol(pdbqt):
    pm = PDBQTMolecule(open(pdbqt).read(), skip_typing=True)
    m = RDKitMolCreate.from_pdbqt_mol(pm, only_cluster_leads=False)
    return m[0]
def rmsd(a, b):
    mh = Chem.RemoveHs(a); nh = Chem.RemoveHs(b)
    return float(rdMolAlign.GetBestRMS(mh, nh))
def contacts(rec_pdb, lig_mol, cutoff=4.0):
    xyz = lig_mol.GetConformer().GetPositions(); res = []
    for l in open(rec_pdb):
        if l.startswith('ATOM') and l[76:78].strip() != 'H':
            p = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
            if np.linalg.norm(xyz - p, axis=1).min() < cutoff: res.append(f"{l[17:20].strip()}{l[22:27].strip()}{l[12:16].strip()}")
    return sorted(set(res))
out = []
pairs = [('AAK1_5L4Q', 'XL_LKB', 'LKB'), ('AAK1_5TE0_5TE0', 'XL_XIN', 'XIN'), ('GAK_4W9X_4W9X', 'baricitinib', '3JW'), ('JAK2_6WTO_6WTO', 'baricitinib', '3JW')]
for rec, lig, code in pairs:
    try:
        r = recs[rec]; smi = ligs[lig]['smiles'] if lig == 'baricitinib' else ligs[lig]['smiles'].replace('[nH+]', 'n').replace('[NH+]', 'N'); cr = crystal_mol(r['src'], code, r['chain'], smi)
        dk = docked_mol(f'{D}/out/{rec}__{lig}.pdbqt'); d = rmsd(cr, dk)
        vr = [l.split() for l in open(f'{D}/out/{rec}__{lig}.pdbqt') if l.startswith('REMARK VINA RESULT')]
        out.append(dict(receptor=rec, ligand=code, crystal_heavy_atoms=cr.GetNumHeavyAtoms(), best_score=float(vr[0][3]), rmsd_top_pose_vs_crystal_A=round(d, 2), n_atoms_within_4A_of_receptor=len(contacts(f"{D}/rec/{rec}.pdb", dk))))
    except Exception as e: out.append(dict(receptor=rec, ligand=code, error=repr(e)[:120]))
redock = pd.DataFrame(out); print(redock.to_string()); redock.to_csv('/app/analysis/tables/redocking_accuracy.csv', index=False)
# contact fingerprints of baricitinib poses
rows = []
for rec in recs:
    f = f'{D}/out/{rec}__baricitinib.pdbqt'
    if not os.path.exists(f): continue
    try:
        dk = docked_mol(f); c = contacts(f'{D}/rec/{rec}.pdb', dk)
        rows.append(dict(receptor=rec, n_contacts_4A=len(c), contacts=' '.join(c)))
    except Exception as e: rows.append(dict(receptor=rec, error=repr(e)[:100]))
pd.DataFrame(rows).to_csv('/app/analysis/tables/baricitinib_contacts.csv', index=False)
for r in rows: print(r.get('receptor'), r.get('n_contacts_4A'), r.get('contacts', r.get('error'))[:400])
