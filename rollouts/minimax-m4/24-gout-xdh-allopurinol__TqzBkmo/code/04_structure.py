"""Structural analysis of XDH ligand complexes (bovine XOR P80457; human XDH P47989)."""
import sys
sys.path.insert(0, '/app/analysis')
from pdbtools import parse_pdb, coords, kabsch, apply
import numpy as np, pandas as pd

PDB = '/app/data/raw/pdb'
LIG = {'8J79': '141', '3BDJ': '141', '3NRZ': 'HPA', '3AMZ': 'URC', '3EUB': 'XAN',
       '3B9J': '290', '1N5X': 'TEI', '3ETR': 'LUZ'}
COF = {'8J79': 'ZXF', '3BDJ': 'EAK', '3NRZ': 'ZXF', '3AMZ': 'ZXF', '3UNC': 'ZXF',
       '3EUB': 'DYI', '3B9J': 'ZXF', '1N5X': 'ZW9', '3ETR': 'ZXF', '2E1Q': 'DYI'}
NAME = {'141': 'oxipurinol', 'HPA': 'hypoxanthine', 'URC': 'uric acid', 'XAN': 'xanthine',
        '290': '2-hydroxy-6-methylpurine', 'TEI': 'TEI-6720 (febuxostat)', 'LUZ': 'lumazine'}

def keep(a):
    """drop alternate conformations B.. and hydrogens"""
    return a['alt'] in (' ', 'A') and a['elem'].upper() not in ('H', 'D')

rows, lig_atoms, ca_atoms = [], {}, {}
for pid in list(LIG.keys()) + ['3UNC', '2E1Q']:
    at = [a for a in parse_pdb(f'{PDB}/{pid}.pdb') if keep(a)]
    chains = {}
    for a in at:
        chains.setdefault(a['chain'], []).append(a)
    prot_chains = {c: [a for a in v if a['rec'] == 'ATOM'] for c, v in chains.items()}
    prot_chains = {c: v for c, v in prot_chains.items() if len(v) > 100}
    if pid in LIG:
        cand = []
        for c, v in chains.items():
            lig = [a for a in v if a['rec'] == 'HETATM' and a['resn'] == LIG[pid]]
            cof = [a for a in v if a['rec'] == 'HETATM' and a['resn'] == COF[pid]]
            mo = [a for a in cof if a['elem'].upper() == 'MO']
            if not lig or not mo:
                continue
            L = coords(lig); M = coords(mo)
            d = np.linalg.norm(L[:, None, :] - M[None, :, :], axis=-1).min()
            cand.append((d, c, lig, mo, cof))
        d_mo, lc, lig, mo, cof = min(cand, key=lambda t: t[0])
        pc = lc if lc in prot_chains else min(prot_chains, key=lambda c: np.linalg.norm(coords(prot_chains[c]).mean(0) - coords(lig).mean(0)))
        prot = prot_chains[pc]
        ca_atoms[pid] = {a['resi']: a for a in prot if a['name'] == 'CA'}
        lig_atoms[pid] = lig
        L = coords(lig)
        mo_at = mo[0]
        mo_xyz = np.array([mo_at['x'], mo_at['y'], mo_at['z']])
        # which ligand atom is closest to Mo
        dl = np.linalg.norm(L - mo_xyz, axis=1)
        i = int(np.argmin(dl))
        # Mo coordination sphere (<3.0 A, cofactor + ligand)
        sphere = [(a['name'], a['elem'], round(float(np.linalg.norm(np.array([a['x'], a['y'], a['z']]) - mo_xyz)), 2))
                  for a in cof if np.linalg.norm(np.array([a['x'], a['y'], a['z']]) - mo_xyz) < 3.0 and a['elem'].upper() != 'MO']
        sphere.append((lig[i]['name'] + '(LIG)', lig[i]['elem'], round(float(dl[i]), 2)))
        sphere.sort(key=lambda t: t[2])
        P = coords(prot)
        D = np.linalg.norm(L[:, None, :] - P[None, :, :], axis=-1).min(0)
        c4 = sorted({(prot[j]['resn'], prot[j]['resi']) for j in np.where(D < 4.0)[0]}, key=lambda t: t[1])
        c5 = sorted({(prot[j]['resn'], prot[j]['resi']) for j in np.where(D < 5.0)[0]}, key=lambda t: t[1])
        ligNO = [a for a in lig if a['elem'].upper() in ('N', 'O')]
        protNO = [a for a in prot if a['elem'].upper() in ('N', 'O')]
        hb = []
        for a in ligNO:
            for b in protNO:
                dd = np.linalg.norm(np.array([a['x'], a['y'], a['z']]) - np.array([b['x'], b['y'], b['z']]))
                if dd < 3.5:
                    hb.append((a['name'], f"{b['resn']}{b['resi']}:{b['name']}", round(float(dd), 2)))
        rows.append(dict(pdb=pid, ligand=NAME[LIG[pid]], lig_resn=LIG[pid], chain=lc, prot_chain=pc,
                         n_lig_heavy=len(lig), d_lig_Mo=round(float(dl[i]), 2), closest_atom=lig[i]['name'],
                         cofactor=COF[pid], Mo_sphere=';'.join(f'{n}({e}):{d}' for n, e, d in sphere),
                         n_contacts_4A=len(c4), contacts_4A=' '.join(f'{r}{k}' for r, k in c4),
                         n_contacts_5A=len(c5), contacts_5A=' '.join(f'{r}{k}' for r, k in c5),
                         n_polar_contacts=len(hb), polar_contacts=';'.join(f'{a}-{b}:{d}' for a, b, d in hb)))
        print(f"{pid} {NAME[LIG[pid]]:26s} ch={lc} heavy_atoms={len(lig)} d(lig-Mo)={dl[i]:.2f} A via {lig[i]['name']}", flush=True)
        print(f"   Mo sphere: {sphere}", flush=True)
        print(f"   4A pocket ({len(c4)}): {' '.join(f'{r}{k}' for r,k in c4)}", flush=True)
    else:
        pc = max(prot_chains, key=lambda c: len(prot_chains[c]))
        ca_atoms[pid] = {a['resi']: a for a in prot_chains[pc] if a['name'] == 'CA'}

df = pd.DataFrame(rows)
df.to_csv('/app/analysis/tables/structure_contacts.tsv', sep='\t', index=False)
print()
print(df[['pdb', 'ligand', 'chain', 'n_lig_heavy', 'd_lig_Mo', 'closest_atom', 'cofactor', 'n_contacts_4A', 'n_polar_contacts']].to_string(index=False))

ref = '3NRZ'
print()
print(f'=== Superposition of catalytic subunits onto {ref} (CA, common residue numbers) ===')
sup = {}
for pid, ca in ca_atoms.items():
    common = sorted(set(ca) & set(ca_atoms[ref]))
    P = np.array([[ca[r]['x'], ca[r]['y'], ca[r]['z']] for r in common])
    Q = np.array([[ca_atoms[ref][r]['x'], ca_atoms[ref][r]['y'], ca_atoms[ref][r]['z']] for r in common])
    R, t = kabsch(P, Q)
    rmsd = float(np.sqrt(((apply(R, t, P) - Q) ** 2).sum(1).mean()))
    sup[pid] = (R, t)
    print(f'{pid}: {len(common)} CA, RMSD to {ref} = {rmsd:.3f} A', flush=True)

poses = {pid: apply(*sup[pid], coords(lig_atoms[pid])) for pid in lig_atoms}
print()
print('=== ligand centroid after superposition (A, in the %s frame) ===' % ref)
for pid, p in poses.items():
    print(f"{pid} {LIG[pid]:4s} n={len(p):2d} centroid={np.round(p.mean(0),2)}", flush=True)
np.save('/app/analysis/tables/ligand_poses_superposed.npy', poses, allow_pickle=True)
named = {pid: {a['name']: poses[pid][i] for i, a in enumerate(lig_atoms[pid])} for pid in poses}
np.save('/app/analysis/tables/ligand_poses_named.npy', named, allow_pickle=True)
print('saved named poses for', list(named))
