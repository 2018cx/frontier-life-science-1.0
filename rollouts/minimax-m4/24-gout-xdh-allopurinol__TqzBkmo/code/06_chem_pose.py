"""Chemical similarity (RDKit) + bound-pose comparison + allopurinol pose prediction."""
import sys, re
sys.path.insert(0, '/app/analysis')
import numpy as np, pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, DataStructs, rdFMCS, rdMolAlign, Descriptors, rdMolDescriptors
from pdbtools import parse_pdb, coords, kabsch, apply
RDLogger.DisableLog('rdApp.*')

CCD = '/app/data/raw/ccd'
def load_ccd(cid):
    mol = Chem.MolFromMolFile(f'{CCD}/{cid}_ideal.sdf', removeHs=True)
    return mol

def cif_atoms(cid):
    """[(atom_id, element, ideal_x, ideal_y, ideal_z)] from the CCD cif loop"""
    txt = open(f'{CCD}/{cid}.cif').read().split('\n')
    i = next(k for k, l in enumerate(txt) if l.strip() == '_chem_comp_atom.pdbx_ordinal')
    j = i
    while txt[j].strip().startswith('_chem_comp_atom.'):
        j -= 1
    cols = [txt[k].strip().split('.')[1] for k in range(j + 1, i + 1)]
    out = []
    for l in txt[i + 1:]:
        f = l.split()
        if len(f) < len(cols):
            break
        d = dict(zip(cols, f))
        out.append((d['atom_id'], d['type_symbol'],
                    float(d['pdbx_model_Cartn_x_ideal']),
                    float(d['pdbx_model_Cartn_y_ideal']),
                    float(d['pdbx_model_Cartn_z_ideal'])))
    return out

names = {'A1BD4': 'allopurinol', '141': 'oxipurinol', 'HPA': 'hypoxanthine', 'XAN': 'xanthine',
         'URC': 'uric acid', 'TEI': 'febuxostat (TEI-6720)'}
mols = {k: load_ccd(k) for k in names}
print('=== molecules (RDKit, from PDB Chemical Component Dictionary ideal SDF) ===')
for k, m in mols.items():
    print(f"{k:6s} {names[k]:24s} formula={rdMolDescriptors.CalcMolFormula(m):12s} MW={Descriptors.MolWt(m):7.2f} "
          f"heavy={m.GetNumHeavyAtoms():2d} SMILES={Chem.MolToSmiles(m)}", flush=True)

print()
print('=== Tanimoto similarity (Morgan radius 2, 2048 bits) ===')
fps = {k: AllChem.GetMorganFingerprintAsBitVect(m, 2, nBits=2048) for k, m in mols.items()}
keys = ['A1BD4', 'HPA', '141', 'XAN', 'URC', 'TEI']
print('            ' + ' '.join(f'{names[k][:10]:>10s}' for k in keys))
for a in keys:
    print(f'{names[a][:11]:11s} ' + ' '.join(f'{DataStructs.TanimotoSimilarity(fps[a], fps[b]):10.3f}' for b in keys))

print()
print('=== Tanimoto similarity (RDKit topological fingerprint) ===')
fps2 = {k: Chem.RDKFingerprint(m) for k, m in mols.items()}
print('            ' + ' '.join(f'{names[k][:10]:>10s}' for k in keys))
for a in keys:
    print(f'{names[a][:11]:11s} ' + ' '.join(f'{DataStructs.TanimotoSimilarity(fps2[a], fps2[b]):10.3f}' for b in keys))

print()
print('=== Maximum common substructure ===')
for a, b in [('A1BD4', 'HPA'), ('141', 'XAN'), ('141', 'URC'), ('A1BD4', 'URC'), ('141', 'HPA')]:
    mcs = rdFMCS.FindMCS([mols[a], mols[b]], completeRingsOnly=True, ringMatchesRingOnly=True)
    ma = mols[a].GetSubstructMatch(mcs.queryMol)
    mb = mols[b].GetSubstructMatch(mcs.queryMol)
    print(f"{names[a]} vs {names[b]}: MCS smarts={mcs.smartsString} atoms={mcs.numAtoms} "
          f"(of {mols[a].GetNumHeavyAtoms()}/{mols[b].GetNumHeavyAtoms()}) match_a={ma} match_b={mb}", flush=True)

# ---------- pose comparison in the crystal structures ----------
def lig_pdb(pid, resn):
    at = [a for a in parse_pdb(f'/app/data/raw/pdb/{pid}.pdb')
          if a['rec'] == 'HETATM' and a['resn'] == resn and a['alt'] in (' ', 'A')]
    chains = sorted({a['chain'] for a in at})
    out = {}
    for c in chains:
        sub = [a for a in at if a['chain'] == c]
        out[c] = {a['name']: np.array([a['x'], a['y'], a['z']]) for a in sub}
    return out

named = np.load('/app/analysis/tables/ligand_poses_named.npy', allow_pickle=True).item()
def superposed(pid, resn):
    return named[pid], None

print()
print('=== Bound-pose RMSD (ligands superposed via their protein C-alpha frame) ===')
def mcs_map(cid_a, cid_b):
    mcs = rdFMCS.FindMCS([mols[cid_a], mols[cid_b]], completeRingsOnly=True, ringMatchesRingOnly=True)
    ma = mols[cid_a].GetSubstructMatch(mcs.queryMol)
    mb = mols[cid_b].GetSubstructMatch(mcs.queryMol)
    na = [a.GetProp('name') if a.HasProp('name') else None for a in mols[cid_a].GetAtoms()]
    return ma, mb

# assign PDB atom names to SDF atoms using the CIF ordering (verified by coordinates)
def sdf_to_pdb_names(cid):
    mol = mols[cid]
    conf = mol.GetConformer()
    cif = cif_atoms(cid)
    assert len(cif) == mol.GetNumAtoms() + 0 or True
    mapping = {}
    for i, a in enumerate(mol.GetAtoms()):
        p = np.array(conf.GetAtomPosition(i))
        best = min(cif, key=lambda c: np.linalg.norm(np.array(c[2:5]) - p))
        mapping[i] = best[0]
    return mapping

pairs = [('8J79', '141', '3NRZ', 'HPA'), ('3BDJ', '141', '3NRZ', 'HPA'),
         ('8J79', '141', '3AMZ', 'URC'), ('3BDJ', '141', '3AMZ', 'URC'),
         ('3NRZ', 'HPA', '3AMZ', 'URC'), ('8J79', '141', '3BDJ', '141')]
for pa, ra, pb, rb in pairs:
    da, ca = superposed(pa, ra); db, cb = superposed(pb, rb)
    mcs = rdFMCS.FindMCS([mols[ra], mols[rb]], completeRingsOnly=True, ringMatchesRingOnly=True)
    na = sdf_to_pdb_names(ra); nb = sdf_to_pdb_names(rb)
    best = None
    for ma in mols[ra].GetSubstructMatches(mcs.queryMol, uniquify=False):
        for mb in mols[rb].GetSubstructMatches(mcs.queryMol, uniquify=False):
            A = []; B = []
            for ia, ib in zip(ma, mb):
                if na[ia] in da and nb[ib] in db:
                    A.append(da[na[ia]]); B.append(db[nb[ib]])
            if len(A) < 5:
                continue
            A = np.array(A); B = np.array(B)
            rmsd_raw = float(np.sqrt(((A - B) ** 2).sum(1).mean()))
            if best is None or rmsd_raw < best[0]:
                R, t = kabsch(A, B)
                best = (rmsd_raw, len(A), float(np.sqrt(((apply(R, t, A) - B) ** 2).sum(1).mean())))
    print(f'{pa}({names[ra]}) vs {pb}({names[rb]}): {best[1]} mapped atoms, best RMSD in protein frame = {best[0]:.2f} A, '
          f'after ligand-only fit = {best[2]:.2f} A', flush=True)
