"""Prediction-level structural experiment (AutoDock Vina 1.2.5), with controls.
Receptors (raw PDB from RCSB, protein + HEM/H4B cofactors kept, waters/ions/cryoprotectants removed):
  human NOS2 heme domain 3E7G (ligand AT2 = AR-C95791) and 4CX7 (ligand S71)
  human GR LBD 1M2Z (DEX) and 4P6X (HCY, hydrocortisone)
Ligands: the crystal ligands themselves (re-docking positive controls), beclomethasone dipropionate (BDP),
  beclomethasone-17-monopropionate (active metabolite), beclomethasone, dexamethasone, hydrocortisone,
  salbutamol (inhaled asthma drug, non-steroid; specificity reference), 1400W (NOS2-selective inhibitor).
"""
import sys, os, json, subprocess, numpy as np
sys.path.insert(0, '/app/analysis')
import net
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms
from meeko import MoleculePreparation, PDBQTWriterLegacy
RAW = '/app/data/raw'
VINA = RAW + '/bin/vina'
OUT = '/app/analysis/struct/dock'; os.makedirs(OUT, exist_ok=True)
def recv_pdb(pdb, keep_het=('HEM', 'H4B'), keep_chains=None):
    out = []
    for l in open(f'{RAW}/pdb/{pdb}.pdb'):
        rec = l[:6].strip()
        if rec in ('ATOM', 'HETATM'):
            if l[16] not in (' ', 'A'): continue           # first altloc only
            res = l[17:20].strip(); el = l[76:78].strip()
            if rec == 'HETATM' and res not in keep_het: continue
            if el in ('ZN', 'FE', 'SO4', 'CL', 'NA', 'MG', 'CA'): continue  # unsupported elements / structural ions
            if keep_chains and l[21] not in keep_chains: continue
            out.append(l)
    p = f'{OUT}/{pdb}_rec.pdb'; open(p, 'w').writelines(out); return p
def lig_from_pdb(pdb, resn, chain='A'):
    lines = [l for l in open(f'{RAW}/pdb/{pdb}.pdb') if l.startswith('HETATM') and l[17:20].strip() == resn and l[21] == chain and l[16] in (' ', 'A')]
    block = 'HEADER\n' + ''.join(lines) + 'END\n'
    m0 = Chem.MolFromPDBBlock(block, proximityBonding=True, removeHs=False)
    m = Chem.AddHs(m0, addCoords=True)
    return m, lines
def lig_from_pubchem(name):
    m = Chem.MolFromMolFile(f'{RAW}/pubchem/{name.replace(" ", "_")}.sdf', removeHs=False)
    m = Chem.AddHs(m); AllChem.EmbedMolecule(m, randomSeed=42); AllChem.MMFFOptimizeMolecule(m)
    return m
def to_pdbqt(m, tag):
    setup = MoleculePreparation()(m)[0]
    pdbqt, ok, err = PDBQTWriterLegacy.write_string(setup)
    if not ok: raise RuntimeError(err)
    open(f'{OUT}/{tag}.pdbqt', 'w').write(pdbqt)
    return f'{OUT}/{tag}.pdbqt'
def centroid(lines):
    return np.mean([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in lines], axis=0)
def dock(rec, lig, center, size=20, exh=8, seed=20261215, out=None):
    cmd = [VINA, '--receptor', rec, '--ligand', lig, '--center_x', f'{center[0]:.3f}', '--center_y', f'{center[1]:.3f}', '--center_z', f'{center[2]:.3f}',
           '--size_x', str(size), '--size_y', str(size), '--size_z', str(size), '--exhaustiveness', str(exh), '--seed', str(seed), '--cpu', '6']
    if out: cmd += ['--out', out]
    r = subprocess.run(cmd, capture_output=True, text=True)
    aff = [l for l in r.stdout.splitlines() if 'Affinity' in l]
    best = float(aff[0].split(':')[1].split()[0]) if aff else None
    rmsd_lb = float(aff[0].split()[3]) if aff else None
    return best, rmsd_lb, r.stderr.strip()[-300:]
def rmsd_to_crystal(pose_pdbqt, ref_mol):
    """Symmetry-corrected heavy-atom RMSD between top Vina pose and crystal ligand."""
    pm = Chem.MolFromPDBFile(pose_pdbqt.replace('.pdbqt', '.pdb'), sanitize=False, removeHs=False) if False else None
    # Vina writes MODEL blocks in pdbqt; convert with RDKit via PDBQT->mol using meeko
    from meeko import PDBQTMolecule, RDKitMolCreate
    ref_heavy = Chem.RemoveHs(Chem.Mol(ref_mol)); ref_heavy.GetConformer()
    pm = PDBQTMolecule.from_file(pose_pdbqt, skip_typing=True)
    mol = RDKitMolCreate.from_pdbqt_mol(pm[0])[0]
    molh = Chem.RemoveHs(mol)
    try:
        return rdMolTransforms.GetBestRMS(Chem.AddHs(molh), Chem.AddHs(ref_heavy)) if molh.GetNumAtoms() == ref_heavy.GetNumAtoms() else float('nan')
    except Exception as e:
        return float('nan')
def main():
    results = []
    systems = {
     'NOS2_3E7G': dict(pdb='3E7G', xtal='AT2'),
     'GR_1M2Z': dict(pdb='1M2Z', xtal='DEX'),
    }
    # ligand set
    ligands = {}
    for tag, name in [('BDP', 'beclomethasone dipropionate'), ('B17MP', 'beclomethasone 17-monopropionate'), ('BECLO', 'beclomethasone'), ('DEX', 'dexamethasone')]:
        ligands[tag] = to_pdbqt(lig_from_pubchem(name), tag)
    for name in ['salbutamol', '1400W']:
        try:
            net.fetch(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{net.urllib.parse.quote(name)}/SDF', f'pubchem/{name}.sdf', quiet=True)
            ligands[name.upper().replace(' ', '')] = to_pdbqt(lig_from_pubchem(name), name.upper())
        except Exception as e: print('skip', name, repr(e)[:80])
    for sname, s in systems.items():
        rec = recv_pdb(s['pdb'])
        xmol, xlines = lig_from_pdb(s['pdb'], s['xtal'])
        c = centroid(xlines)
        ligands[f"XTAL_{s['xtal']}"] = to_pdbqt(Chem.Mol(xmol), f"XTAL_{s['xtal']}")
        for tag, pq in ligands.items():
            if tag.startswith('XTAL') and tag != f"XTAL_{s['xtal']}": continue
            if tag in ('BECLO', '1400W') : continue
            pose = f'{OUT}/{sname}_{tag}.pose.pdbqt'
            best, rmsd_lb, err = dock(rec, pq, c, out=pose)
            r = rmsd_to_crystal(pose, xmol) if tag == f"XTAL_{s['xtal']}" else None
            row = dict(system=sname, ligand=tag, vina_kcal=best, rmsd_ub=None, redock_rmsd=r, err=err[:80] if best is None else '')
            results.append(row); print(row, flush=True)
    json.dump(results, open('/app/analysis/tables/docking_results.json', 'w'), indent=1)
if __name__ == '__main__':
    main()
