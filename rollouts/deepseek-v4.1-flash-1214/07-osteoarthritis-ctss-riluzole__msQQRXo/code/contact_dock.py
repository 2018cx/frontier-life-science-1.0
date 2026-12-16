"""Rigid-receptor contact-potential screen with redocking and assay controls.

This is a transparent geometric screen built from three-dimensional coordinates,
not AutoDock Vina and not a binding-energy calculation. The output is interpreted
only together with the direct biochemical assay and positive/negative controls.
"""
import json
import math
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors
from scipy.spatial.transform import Rotation
from scipy.optimize import minimize
from scipy.ndimage import map_coordinates


RAW = Path('/app/data/raw')
OUT = Path('/app/analysis/out')
RNG = np.random.default_rng(20261216)

VDW = {'C': 1.70, 'N': 1.55, 'O': 1.52, 'S': 1.80, 'F': 1.47,
       'Cl': 1.75, 'Br': 1.85, 'I': 1.98, 'P': 1.80, 'B': 1.92,
       'Si': 2.10, 'Se': 1.90}
POLAR = {'N', 'O', 'F'}
HYDROPHOBIC = {'C', 'S', 'Cl', 'Br', 'I'}


def heavy_atoms_of_residue(residue):
    return [a for a in residue if a.element != 'H']


def get_ligand(structure, ligand_name, chain_id=None, resseq=None):
    hits = []
    for model in structure:
        for residue in model.get_residues():
            if residue.resname == ligand_name:
                if resseq is not None and residue.id[1] != resseq:
                    continue
                if chain_id is not None and residue.get_parent().id != chain_id:
                    continue
                hits.append(residue)
    if not hits:
        raise RuntimeError(f'ligand {ligand_name} not found')
    if len(hits) > 1:
        raise RuntimeError(f'multiple {ligand_name} residues: {len(hits)}')
    return hits[0]


class GridPocket:
    def __init__(self, protein_atoms, ligand_atoms, spacing=0.6, half_width=11.0):
        self.center = np.mean([a.coord for a in ligand_atoms], axis=0).astype(float)
        self.spacing = spacing
        self.origin = self.center - half_width
        n = int(round(2 * half_width / spacing)) + 1
        self.shape = (n, n, n)
        axes = [self.origin[d] + np.arange(n) * spacing for d in range(3)]
        xx, yy, zz = np.meshgrid(*axes, indexing='ij')
        points = np.stack([xx.ravel(), yy.ravel(), zz.ravel()], axis=1)

        coords = np.array([a.coord for a in protein_atoms], dtype=float)
        elems = [a.element for a in protein_atoms]
        # Keep receptor atoms that can plausibly contact a pose in the search box.
        keep = np.linalg.norm(coords - self.center, axis=1) <= 17.5
        coords = coords[keep]
        elems = [e for e, k in zip(elems, keep) if k]
        radii = np.array([VDW.get(e, 1.75) for e in elems])
        rec_hydro = np.array([e in HYDROPHOBIC for e in elems])
        rec_polar = np.array([e in {'N', 'O'} for e in elems])
        self.protein_count = len(coords)
        self.ligand_center = self.center
        self.grids = {}

        for le in sorted({a.element for a in ligand_atoms}):
            li_rad = VDW.get(le, 1.75)
            li_hydro = le in HYDROPHOBIC
            li_polar = le in {'N', 'O'}
            vals = np.zeros(len(points), dtype=np.float32)
            for start in range(0, len(points), 3000):
                p = points[start:start + 3000]
                d2 = ((p[:, None, :] - coords[None, :, :]) ** 2).sum(axis=2)
                d = np.sqrt(d2)
                repel_start = 0.76 * (li_rad + radii[None, :])
                overlap = np.maximum(0.0, repel_start - d)
                e_map = 25.0 * overlap ** 2

                contact_center = 1.04 * (li_rad + radii[None, :])
                if li_hydro:
                    weight = np.where(rec_hydro[None, :], 0.85, 0.15)
                else:
                    weight = np.full((1, len(coords)), 0.15, dtype=float)
                contact = -weight * np.exp(-0.5 * ((d - contact_center) / 0.78) ** 2)

                if li_polar:
                    hbond = -1.05 * rec_polar[None, :] * np.exp(-0.5 * ((d - 2.95) / 0.48) ** 2)
                elif le == 'F':
                    hbond = -0.16 * rec_polar[None, :] * np.exp(-0.5 * ((d - 3.05) / 0.50) ** 2)
                else:
                    hbond = 0.0
                vals[start:start + 3000] = (e_map + contact + hbond).sum(axis=1)
            self.grids[le] = vals.reshape(self.shape)

    def _coords_to_indices(self, xyz):
        return (xyz - self.origin) / self.spacing

    def score_coords(self, xyz, elements):
        idx = self._coords_to_indices(xyz)
        inside = np.all((idx >= 0) & (idx <= np.array(self.shape)[None, :] - 1), axis=1)
        if not np.all(inside):
            return 3.0 * int((~inside).sum()) + 100.0
        total = 0.0
        for atom_idx, element in enumerate(elements):
            total += float(map_coordinates(self.grids[element], idx[[atom_idx]].T,
                                           order=1, mode='constant', cval=3.0)[0])
        return total

    def grid_quantized_scores(self, poses, elements):
        # poses: batch x atoms x 3. Nearest grid lookup for rapid global sampling.
        idx = np.rint((poses - self.origin) / self.spacing).astype(np.int32)
        ok = np.all((idx >= 0) & (idx < np.array(self.shape)[None, None, :]), axis=2)
        safe = np.clip(idx, 0, np.array(self.shape)[None, None, :] - 1)
        total = np.where(ok, 0.0, 3.0).sum(axis=1)
        for atom_idx, element in enumerate(elements):
            total += self.grids[element][safe[:, atom_idx, 0], safe[:, atom_idx, 1], safe[:, atom_idx, 2]]
        return total


def random_rotation_matrices(n):
    q = RNG.normal(size=(n, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    x, y, z, w = q.T
    return np.stack([
        np.stack([1 - 2*(y*y + z*z), 2*(x*y - z*w), 2*(x*z + y*w)], axis=1),
        np.stack([2*(x*y + z*w), 1 - 2*(x*x + z*z), 2*(y*z - x*w)], axis=1),
        np.stack([2*(x*z - y*w), 2*(y*z + x*w), 1 - 2*(x*x + y*y)], axis=1),
    ], axis=1)


def sample_unit_ball(n, radius):
    v = RNG.normal(size=(n, 3))
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    r = radius * RNG.random(n) ** (1.0 / 3.0)
    return v * r[:, None]


def optimize_pose(grid, coords, elements, rotvec, trans):
    centered = coords - coords.mean(axis=0)

    def energy(theta):
        rot = Rotation.from_rotvec(theta[:3]).as_matrix()
        xyz = centered @ rot.T + grid.center + theta[3:6]
        drift = np.linalg.norm(theta[3:6])
        boundary = 1.5 * max(0.0, drift - 5.0) ** 2
        return grid.score_coords(xyz, elements) + boundary

    res = minimize(energy, np.r_[rotvec, trans], method='Powell',
                   options={'maxiter': 80, 'xtol': 1e-3, 'ftol': 1e-4})
    rot = Rotation.from_rotvec(res.x[:3]).as_matrix()
    xyz = centered @ rot.T + grid.center + res.x[3:6]
    return float(res.fun), xyz, res.x


def dock_conformer(grid, coords, elements, n_random=10000, n_refine=4):
    centered = coords - coords.mean(axis=0)
    rots = random_rotation_matrices(n_random)
    translations = sample_unit_ball(n_random, 4.0)
    poses = np.einsum('bij,aj->bai', rots, centered) + grid.center[None, None, :] + translations[:, None, :]
    scores = grid.grid_quantized_scores(poses, elements)
    top = np.argsort(scores)[:n_refine]
    refined = []
    for k in top:
        rotvec = Rotation.from_matrix(rots[k]).as_rotvec()
        refined.append(optimize_pose(grid, coords, elements, rotvec, translations[k]))
    refined.sort(key=lambda x: x[0])
    return refined[0], scores


def crystal_ligand(pdb_path, ligand_name, resseq=None):
    p = PDBParser(QUIET=True)
    s = p.get_structure(ligand_name, str(pdb_path))[0]
    res = next(
        r for r in s.get_residues()
        if r.resname == ligand_name
        and (resseq is None or r.id[1] == resseq)
    )
    atoms = heavy_atoms_of_residue(res)
    coords = np.array([a.coord for a in atoms], dtype=float)
    elems = [a.element for a in atoms]
    return coords, elems


def read_controls():
    supplier = Chem.SDMolSupplier(str(RAW / 'aid501_controls_3d.sdf'), removeHs=True)
    mols = [m for m in supplier if m is not None]
    props = {int(x['CID']): x for x in json.load(open(OUT / 'aid501_selected_properties.json'))}
    records = []
    for mol in mols:
        cid = int(mol.GetProp('PUBCHEM_COMPOUND_CID'))
        records.append((cid, mol, props[cid]))
    return records


def conformers_for_mol(mol, seed, max_confs=6):
    # Keep the deposited PubChem 3D conformer and add ETKDG/MMFF conformers.
    mol = Chem.Mol(mol)
    mol.RemoveAllConformers()
    coords_list = []
    # recover original coordinates from a fresh parse later; this helper is unused
    raise NotImplementedError


def main():
    import sys
    mode = sys.argv[1] if len(sys.argv) > 1 else 'redock'
    pdb = PDBParser(QUIET=True)
    struct2 = pdb.get_structure('2f1g', str(RAW / '2F1G.pdb'))[0]
    protein = [a for a in struct2['A'].get_atoms() if a.element != 'H']
    gnf = get_ligand(pdb.get_structure('lig', str(RAW / '2F1G.pdb')), 'GNF', resseq=3425)
    gnf_atoms = heavy_atoms_of_residue(gnf)
    grid = GridPocket(protein, gnf_atoms, spacing=0.6, half_width=11.0)
    print('grid', grid.shape, 'receptor atoms', grid.protein_count, 'pocket center', grid.center, flush=True)

    # Redocking positive control must independently recover the crystallographic pose.
    g_coords = np.array([a.coord for a in gnf_atoms], dtype=float)
    g_elems = [a.element for a in gnf_atoms]
    crystal_score = grid.score_coords(g_coords, g_elems)
    best, rand_scores = dock_conformer(grid, g_coords, g_elems, n_random=15000, n_refine=6)
    rmsd = float(np.sqrt(np.mean(np.sum((best[1] - g_coords) ** 2, axis=1))))
    redock = {
        'pdb': '2F1G', 'ligand': 'GNF', 'atoms': len(g_coords),
        'crystal_pose_energy': crystal_score,
        'best_redocked_energy': best[0],
        'redocked_RMSD_A_same_atom_order': rmsd,
        'random_score_min': float(rand_scores.min()),
        'random_score_median': float(np.median(rand_scores)),
        'random_score_95pct': float(np.quantile(rand_scores, 0.95)),
    }
    print('REDOCK', json.dumps(redock, indent=2), flush=True)
    (OUT / 'contact_dock_redock.json').write_text(json.dumps(redock, indent=2))
    if mode == 'redock':
        return

    # Crystal ligand from a second structure is an additional positive structural control.
    fz_coords, fz_elems = crystal_ligand(RAW / '4P6G.pdb', '2FZ', resseq=6809)
    fz_best, _ = dock_conformer(grid, fz_coords, fz_elems, n_random=10000, n_refine=4)
    fz = {'source': '4P6G', 'ligand': '2FZ', 'atoms': len(fz_coords),
          'best_energy_docked_into_2F1G': fz_best[0],
          'energy_per_heavy_atom': fz_best[0] / len(fz_coords)}

    records = read_controls()
    results = []
    for idx, (cid, mol, prop) in enumerate(records):
        original_coords = np.array(mol.GetConformer().GetPositions(), dtype=float)
        elems = [a.GetSymbol() for a in mol.GetAtoms()]
        if mol.GetNumAtoms() != len(original_coords):
            raise RuntimeError('heavy atom coordinate mismatch')
        # Add independent RDKit conformers while retaining PubChem's conformer.
        confs = [original_coords]
        rotors = rdMolDescriptors.CalcNumRotatableBonds(mol)
        n_new = 1 if rotors <= 1 else (3 if rotors <= 4 else 5)
        work = Chem.Mol(mol)
        work.RemoveAllConformers()
        params = AllChem.ETKDGv3()
        params.randomSeed = 1600 + cid
        params.pruneRmsThresh = 0.35
        params.numThreads = 1
        try:
            ids = AllChem.EmbedMultipleConfs(work, numConfs=n_new, params=params)
            if len(ids):
                try:
                    AllChem.MMFFOptimizeMoleculeConfs(work, numThreads=1, maxIters=300)
                except Exception:
                    pass
                for conf_id in ids:
                    c = np.array(work.GetConformer(conf_id).GetPositions(), dtype=float)
                    confs.append(c)
        except Exception:
            pass
        conformer_results = []
        for coords in confs:
            best_pose, random_scores = dock_conformer(
                grid, coords, elems, n_random=7000, n_refine=3
            )
            conformer_results.append({
                'energy': best_pose[0],
                'random_min': float(random_scores.min()),
                'pose_atoms': len(coords),
            })
        best_conf = min(conformer_results, key=lambda x: x['energy'])
        results.append({
            'CID': cid,
            'group': prop['AID501_group'],
            'MolecularWeight': float(prop['MolecularWeight']),
            'HeavyAtomCount': int(prop['HeavyAtomCount']),
            'RotatableBondCount': int(prop['RotatableBondCount']),
            'XLogP': prop.get('XLogP'),
            'TPSA': prop.get('TPSA'),
            'SMILES': prop.get('ConnectivitySMILES') or prop.get('CanonicalSMILES'),
            'conformers_docked': len(confs),
            'raw_conformers_generated': len(confs) - 1,
            'best_contact_energy': best_conf['energy'],
            'contact_energy_per_heavy_atom': best_conf['energy'] / len(elems),
            'conformer_energies': [x['energy'] for x in conformer_results],
        })
        print(idx + 1, cid, prop['AID501_group'], f"{best_conf['energy']:.3f}", flush=True)

    results_with_crystal = results + [
        {'CID': 'GNF', 'group': 'crystal_binder', 'MolecularWeight': None,
         'HeavyAtomCount': len(g_elems), 'best_contact_energy': best[0],
         'contact_energy_per_heavy_atom': best[0] / len(g_elems)},
        {'CID': '2FZ', 'group': 'crystal_binder', 'MolecularWeight': None,
         'HeavyAtomCount': len(fz_elems), 'best_contact_energy': fz_best[0],
         'contact_energy_per_heavy_atom': fz_best[0] / len(fz_elems)},
    ]
    (OUT / 'contact_dock_controls.json').write_text(json.dumps({
        'method': 'rigid-receptor geometric contact-potential screen; not a binding free energy',
        'receptor': 'human cathepsin S, 2F1G chain A',
        'redock': redock,
        'cross_structural_control': fz,
        'results': results_with_crystal,
    }, indent=2))

    # Concise ranking summary.
    import pandas as pd
    df = pd.DataFrame(results)
    rows=[]
    for group in ['active', 'inactive']:
        q = df[df['group'] == group]
        rows.append({
            'group': group, 'n': len(q),
            'energy_median': q['best_contact_energy'].median(),
            'energy_mean': q['best_contact_energy'].mean(),
            'LE_median': q['contact_energy_per_heavy_atom'].median(),
            'MW_median': q['MolecularWeight'].median(),
        })
    print('\nCONTROL GROUP SUMMARY')
    print(pd.DataFrame(rows).to_string(index=False))
    r = df[df['CID'] == 5070].iloc[0]
    print('\nRILUZOLE', r[['best_contact_energy','contact_energy_per_heavy_atom','HeavyAtomCount','MolecularWeight']].to_dict())
    for group in ['active', 'inactive']:
        q = df[df['group'] == group]
        raw_pct = 100 * (df.loc[df.CID == 5070, 'best_contact_energy'].iloc[0] > q['best_contact_energy']).mean()
        le_pct = 100 * (df.loc[df.CID == 5070, 'contact_energy_per_heavy_atom'].iloc[0] >
                        q['contact_energy_per_heavy_atom']).mean()
        print(group, 'fraction more favorable than riluzole raw', raw_pct, 'LE', le_pct)


if __name__ == '__main__':
    main()
