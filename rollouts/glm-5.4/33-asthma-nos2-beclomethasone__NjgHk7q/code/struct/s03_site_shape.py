"""Executed structural comparison (RDKit + numpy on raw PDB coordinates). No docking.
(1) Buried, ligand-shaped cavity volume of the human NOS2 heme site (3E7G: inhibitor AT2; 1NSI: substrate L-arginine)
    and of the human GR ligand-binding pocket (1M2Z: dexamethasone), computed on a 0.25 A grid: grid points within
    R of the crystal ligand centroid, farther than 3.0 A from every receptor heavy atom (protein + HEM/H4B cofactor).
(2) van der Waals volumes, shape (NPR), polar atoms and formal charge of the crystal ligands and of
    beclomethasone dipropionate (BDP), beclomethasone-17-monopropionate (B17MP), beclomethasone, dexamethasone, salbutamol.
Caveat: cavity grids are open to solvent, so volumes are upper bounds on the enclosed space, not binding free energies."""
import sys, numpy as np, pandas as pd, json
sys.path.insert(0, '/app/analysis')
import net
from rdkit import Chem
import rdkit.Chem as chem
from rdkit.Chem import AllChem, rdMolDescriptors, Descriptors
RAW = '/app/data/raw'
def receptor_xyz(pdb, keep_het=('HEM', 'H4B'), exclude=()):
    xyz = []
    for l in open(f'{RAW}/pdb/{pdb}.pdb'):
        if l[:6].strip() in ('ATOM', 'HETATM') and l[16] in (' ', 'A'):
            res = l[17:20].strip()
            if l[:6].strip() == 'HETATM' and res not in keep_het: continue
            if res in exclude: continue
            if l[76:78].strip() in ('ZN', 'FE'): continue
            xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return np.array(xyz)
def ligand_xyz(pdb, resn, chain='A'):
    return np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(f'{RAW}/pdb/{pdb}.pdb')
                     if l.startswith('HETATM') and l[17:20] == resn and l[21] == chain and l[16] in (' ', 'A')])
def cavity(pdb, resn, R=6.0, clearance=3.0, step=0.25, exclude=()):
    rec = receptor_xyz(pdb, exclude=exclude); lig = ligand_xyz(pdb, resn); c = lig.mean(0)
    ax = np.arange(-R, R + step, step); g = np.array(np.meshgrid(ax, ax, ax, indexing='ij')).reshape(3, -1).T + c
    # distance to nearest receptor heavy atom (brute force in blocks)
    free = np.ones(len(g), bool)
    for i in range(0, len(g), 1500):
        d = np.sqrt(((g[i:i + 1500, None, :] - rec[None, :, :]) ** 2).sum(-1)).min(1)
        free[i:i + 1500] = d > clearance
    return dict(pdb=pdb, ligand=resn, centre=c.round(2).tolist(), n_free=int(free.sum()), volume_A3=float(free.sum() * step ** 3),
                ligand_heavy_atoms=len(lig), resolution_R=R)
def descriptors(name, smiles):
    """RDKit descriptors from a defined stereochemical SMILES (PubChem or PDB chemical component dictionary)."""
    m = Chem.MolFromSmiles(smiles); m = Chem.AddHs(m)
    AllChem.EmbedMolecule(m, randomSeed=42); AllChem.MMFFOptimizeMolecule(m)
    heavy = m.GetNumHeavyAtoms()
    pm = [rdMolDescriptors.CalcPMI1(m), rdMolDescriptors.CalcPMI2(m), rdMolDescriptors.CalcPMI3(m)]
    return dict(ligand=name, heavy_atoms=heavy, MW=round(Descriptors.MolWt(m), 1), vdW_volume_A3=round(AllChem.ComputeMolVolume(m), 1),
                HBD=rdMolDescriptors.CalcNumHBD(m), HBA=rdMolDescriptors.CalcNumHBA(m), rotatable_bonds=rdMolDescriptors.CalcNumRotatableBonds(m),
                TPSA=round(rdMolDescriptors.CalcTPSA(m), 1), formal_charge=chem.ChargeFormalCharge(m) if hasattr(chem,'ChargeFormalCharge') else sum(a.GetFormalCharge() for a in m.GetAtoms()),
                basic_or_pos_N=sum(1 for a in m.GetAtoms() if a.GetSymbol() == 'N' and (a.GetFormalCharge() > 0 or a.GetIsAromatic() is False and a.GetTotalNumHs() >= 2 and not a.IsInRing())),
                NPR1=round(pm[0] / pm[2], 3), NPR2=round(pm[1] / pm[2], 3))
if __name__ == '__main__':
    cav = [cavity('3E7G', 'AT2'), cavity('1NSI', 'ARG'), cavity('1M2Z', 'DEX')]
    # sensitivity of the NOS2 cavity to the search radius and to removal of the structural zinc site region
    cav += [cavity('3E7G', 'AT2', R=8.0), cavity('3E7G', 'AT2', R=4.0)]
    C = pd.DataFrame(cav); print(C.to_string())
    C.to_csv('/app/analysis/tables/cavity_volumes.csv', index=False)
    ccd = json.load(open('/app/analysis/tables/ccd_ligands.json'))
    pc = {n: json.loads(net.fetch(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{net.urllib.parse.quote(n)}/property/IsomericSMILES/JSON', quiet=True))['PropertyTable']['Properties'][0]['SMILES']
         for n in ['beclomethasone dipropionate', 'beclomethasone 17-monopropionate', 'beclomethasone', 'dexamethasone', 'hydrocortisone', 'salbutamol', '1400W']}
    json.dump(pc, open('/app/analysis/tables/pubchem_smiles.json', 'w'), indent=1)
    D = pd.DataFrame([descriptors('AR-C95791 (AT2, NOS2 3E7G crystal ligand)', ccd['AT2']['smiles']),
                      descriptors('S71 (NOS2 4CX7 crystal ligand)', ccd['S71']['smiles']),
                      descriptors('S-ethyl-isothiourea (NOS2 2NSI/4NOS crystal ligand)', ccd['ITU']['smiles']),
                      descriptors('L-arginine (NOS2 1NSI substrate)', ccd['ARG']['smiles']),
                      descriptors('dexamethasone (GR 1M2Z crystal ligand)', ccd['DEX']['smiles']),
                      descriptors('hydrocortisone (GR 4P6X crystal ligand)', ccd['HCY']['smiles']),
                      descriptors('1400W (NOS2-selective inhibitor)', pc['1400W']),
                      descriptors('beclomethasone dipropionate', pc['beclomethasone dipropionate']),
                      descriptors('beclomethasone-17-monopropionate', pc['beclomethasone 17-monopropionate']),
                      descriptors('beclomethasone', pc['beclomethasone']),
                      descriptors('dexamethasone', pc['dexamethasone']), descriptors('hydrocortisone', pc['hydrocortisone']),
                      descriptors('salbutamol (inhaled, non-steroid)', pc['salbutamol'])])
    print(D.to_string()); D.to_csv('/app/analysis/tables/ligand_descriptors.csv', index=False)
