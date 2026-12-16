"""Receptor / ligand preparation for AutoDock Vina 1.2.5.
Receptor: PDBFixer (openmm) rebuilds missing heavy atoms in present residues (no loop modelling),
adds hydrogens at pH 7.4; non-polar hydrogens are merged and atoms are typed G/NA/OA/SA.
Ligand: RDKit ETKDGv3 embedding + MMFF94, converted to PDBQT with Meeko (default protonation)."""
import sys, numpy as np, pandas as pd
from pdbfixer import PDBFixer
from openmm.app import PDBFile
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy

def prep_receptor(pdb, chain, out_pdbqt, out_pdb=None):
    f = PDBFixer(filename=pdb)
    f.removeHeterogens(keepWater=False)
    f.findMissingResidues(); f.missingResidues = {}
    f.findNonstandardResidues(); f.replaceNonstandardResidues()
    f.findMissingAtoms()
    f.addMissingAtoms()
    f.addMissingHydrogens(7.4)
    import io
    s = io.StringIO(); PDBFile.writeFile(f.topology, f.positions, s, keepIds=True)
    if out_pdb: open(out_pdb, 'w').write(s.getvalue())
    lines = [l for l in s.getvalue().splitlines() if l.startswith(('ATOM', 'HETATM')) and l[21] == chain]
    xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in lines])
    elem = [l[76:78].strip() or l[12:16].strip()[0] for l in lines]
    out = ['REMARK  prepared by analysis/docking/prep.py (PDBFixer pH 7.4, nonpolar H merged)']
    for i, l in enumerate(lines):
        e = elem[i]
        if e == 'H':
            # keep only hydrogens bonded to N/O/S
            d = np.sqrt(((xyz - xyz[i]) ** 2).sum(1)); d[i] = 9
            nb = elem[int(np.argmin(d))]
            if nb not in ('N', 'O', 'S'): continue
            t = 'HD'
        else:
            t = {'C': 'C', 'N': 'NA', 'O': 'OA', 'S': 'SA'}.get(e)
            if t is None: continue
        name = l[12:16]
        out.append(f"ATOM  {i+1:5d} {name:4s} {l[17:20]} {l[21]}{l[22:27]}   {xyz[i,0]:8.3f}{xyz[i,1]:8.3f}{xyz[i,2]:8.3f}  0.00  0.00  {0.0:9.3f} {t}")
    out.append('TER')
    open(out_pdbqt, 'w').write('\n'.join(out) + '\n')
    return out_pdbqt

def prep_ligand(smiles, out_pdbqt, seed=42, n_conf=30):
    m = Chem.MolFromSmiles(smiles); m = Chem.AddHs(m)
    ps = AllChem.ETKDGv3(); ps.randomSeed = seed; ps.numThreads = 0; ps.pruneRmsThresh = 0.5
    cids = AllChem.EmbedMultipleConfs(m, numConfs=n_conf, params=ps)
    if len(cids) == 0: raise RuntimeError('embedding failed')
    r = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000)
    # keep the lowest-energy conformer
    best = int(pd.Series([e for (c, e) in r]).idxmin())
    mh = Chem.Mol(m, confId=best); mh.RemoveAllConformers(); mh.AddConformer(m.GetConformer(best), assignId=True)
    Chem.MolToMolFile(mh, out_pdbqt.replace('.pdbqt', '.mol'))
    prep = MoleculePreparation()
    setup = prep(mh)[0]
    pdbqt = PDBQTWriterLegacy.write_string(setup)[0]
    open(out_pdbqt, 'w').write(pdbqt)
    return len(cids), r[best][1]

def ligand_centroid(pdb, resname, chain=None):
    xs = []
    for l in (open(pdb, 'rt') if pdb.endswith('.gz') else open(pdb)):
        if l.startswith('HETATM') and l[17:20].strip() == resname and (chain is None or l[21] == chain):
            xs.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return np.array(xs)

def pdb_to_mol_from_pdb(pdb, resname, chain, smiles):
    """Build an RDKit mol with crystal coordinates for an achiral ligand (template bond orders)."""
    from rdkit.Chem import rdDetermineBonds
    block = []
    for l in (open(pdb, 'rt') if pdb.endswith('.gz') else open(pdb)):
        if l.startswith('HETATM') and l[17:20].strip() == resname and l[21] == chain: block.append(l)
    m = Chem.MolFromPDBBlock(''.join(block), removeHs=False, proximityBonding=True)
    ref = Chem.MolFromSmiles(smiles)
    m = AllChem.AssignBondOrdersFromTemplate(ref, Chem.RemoveHs(m))
    return m

if __name__ == '__main__':
    a = sys.argv
    if a[1] == 'rec': prep_receptor(a[2], a[3], a[4], a[5] if len(a) > 5 else None)
    if a[1] == 'lig': print(prep_ligand(a[2], a[3]))
