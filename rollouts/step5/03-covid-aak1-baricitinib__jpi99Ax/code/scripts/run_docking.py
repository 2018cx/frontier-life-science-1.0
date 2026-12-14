import concurrent.futures, json, pathlib, subprocess
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolAlign

ROOT = pathlib.Path('/app/analysis')
RAW = ROOT / 'raw/structures'
DOCK = ROOT / 'docking'
SMINA = ROOT / 'bin/smina'
PREP_REC = '/home/agent/.local/bin/mk_prepare_receptor.py'
PREP_LIG = '/home/agent/.local/bin/mk_prepare_ligand.py'
STRUCTURES = {
    '9QB5': 'F7I',
    '5TE0': 'XIN',
    '5L4Q': 'LKB',
    '4WSQ': 'KSA',
    '8GMC': 'YFV',
    '8GMD': 'ZRR',
    '6VN8': '3JW',
    '4W9X': '3JW',
}

def heavy_coords_from_pdb(path, comp_id):
    coords = []
    seen = set()
    for line in path.read_text().splitlines():
        if not line.startswith('HETATM') or line[17:20].strip() != comp_id:
            continue
        element = line[76:78].strip()
        if element == 'H':
            continue
        key = (line[12:16].strip(), line[26], line[16])
        if key in seen:
            continue
        seen.add(key)
        coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    if not coords:
        raise ValueError(f'no heavy atoms for {path} {comp_id}')
    return np.array(coords)

def crystal_ligand_mol(path, comp_id):
    lines = [line for line in path.read_text().splitlines() if line.startswith('HETATM') and line[17:20].strip() == comp_id]
    if not lines:
        raise ValueError(f'no ligand {comp_id} in {path}')
    mol = Chem.MolFromPDBBlock('\n'.join(lines) + '\nEND\n', sanitize=True, removeHs=True)
    if mol is None:
        mol = Chem.MolFromPDBBlock('\n'.join(lines) + '\nEND\n', sanitize=False, removeHs=True)
    if mol is None:
        raise ValueError(f'could not parse crystal ligand {comp_id}')
    return mol

def prepare(entry_id, native_id):
    out = DOCK / entry_id
    out.mkdir(parents=True, exist_ok=True)
    pdb = RAW / f'{entry_id}.pdb'
    coords = heavy_coords_from_pdb(pdb, native_id)
    center = coords.mean(axis=0)
    receptor_pdb = out / 'receptor.pdb'
    protein_lines = [line for line in pdb.read_text().splitlines() if line.startswith('ATOM  ')]
    receptor_pdb.write_text('\n'.join(protein_lines) + '\n')
    cmd = [PREP_REC, '--read_pdb', str(receptor_pdb), '-p', str(out / 'receptor.pdbqt'), '-o', str(out / 'receptor'),
           '--box_center', *[str(x) for x in center], '--box_size', '24', '24', '24',
           '--allow_bad_res', '--default_altloc', 'A']
    with (out / 'prep_receptor.log').open('w') as log:
        subprocess.run(cmd, check=True, stdout=log, stderr=subprocess.STDOUT)
    for comp_id in sorted(set(['3JW', native_id])):
        sdf = RAW / f'{comp_id}_ideal.sdf'
        if not sdf.exists():
            raise FileNotFoundError(sdf)
        with (out / f'prep_{comp_id}.log').open('w') as log:
            subprocess.run([PREP_LIG, '-i', str(sdf), '-o', str(out / f'{comp_id}.pdbqt')], check=True, stdout=log, stderr=subprocess.STDOUT)
    (out / 'box.json').write_text(json.dumps({'entry_id': entry_id, 'native_ligand': native_id, 'center': center.tolist(), 'size': [24,24,24]}, indent=2) + '\n')
    return out, center

def dock_one(entry_id, native_id, ligand_id):
    out = DOCK / entry_id
    if not (out / 'receptor.pdbqt').exists():
        prepare(entry_id, native_id)
    box = json.loads((out / 'box.json').read_text())
    center = box['center']
    stem = f'{ligand_id}_' + ('redock' if ligand_id == native_id else 'baricitinib')
    output = out / f'{stem}.sdf'
    log = out / f'{stem}.log'
    cmd = [str(SMINA), '-r', str(out / 'receptor.pdbqt'), '-l', str(out / f'{ligand_id}.pdbqt'),
           '--center_x', str(center[0]), '--center_y', str(center[1]), '--center_z', str(center[2]),
           '--size_x', '24', '--size_y', '24', '--size_z', '24',
           '--num_modes', '20', '--exhaustiveness', '32', '--energy_range', '5',
           '--seed', '20261210', '--cpu', '1', '-o', str(output), '--log', str(log)]
    with (out / f'{stem}.command.log').open('w') as handle:
        subprocess.run(cmd, check=True, stdout=handle, stderr=subprocess.STDOUT)
    return entry_id, ligand_id, output

jobs = []
for entry_id, native_id in STRUCTURES.items():
    prepare(entry_id, native_id)
    jobs.append((entry_id, native_id, '3JW'))
    if native_id != '3JW':
        jobs.append((entry_id, native_id, native_id))

with concurrent.futures.ThreadPoolExecutor(max_workers=4) as executor:
    completed = list(executor.map(lambda args: dock_one(*args), jobs))

results = []
for entry_id, ligand_id, output in completed:
    native_id = STRUCTURES[entry_id]
    out = DOCK / entry_id
    box = json.loads((out / 'box.json').read_text())
    mols = [mol for mol in Chem.SDMolSupplier(str(output), removeHs=True) if mol is not None]
    if not mols:
        raise ValueError(f'no docked poses in {output}')
    scores = [float(mol.GetProp('minimizedAffinity')) for mol in mols if mol.HasProp('minimizedAffinity')]
    top = mols[0]
    top_coords = top.GetConformer().GetPositions()
    native_coords = heavy_coords_from_pdb(RAW / f'{entry_id}.pdb', native_id)
    centroid_distance = float(np.linalg.norm(top_coords.mean(axis=0) - native_coords.mean(axis=0)))
    distances = np.linalg.norm(top_coords[:, None, :] - native_coords[None, :, :], axis=2)
    native_atoms_within_2A = float(np.mean(distances.min(axis=0) < 2.0))
    result = {
        'entry_id': entry_id,
        'ligand_id': ligand_id,
        'role': 'redock_control' if ligand_id == native_id else 'baricitinib',
        'n_poses': len(mols),
        'best_affinity_kcal_mol': min(scores) if scores else None,
        'top_pose_centroid_distance_to_native_A': centroid_distance,
        'native_heavy_atoms_within_2A_of_top_pose_fraction': native_atoms_within_2A,
    }
    if ligand_id == native_id:
        ref = crystal_ligand_mol(RAW / f'{entry_id}.pdb', native_id)
        try:
            rmsd = rdMolAlign.GetBestRMS(Chem.Mol(top), ref, maxMatches=1000000)
            result['redock_heavy_atom_RMSD_to_crystal_A'] = float(rmsd)
        except Exception as exc:
            result['redock_RMSD_error'] = repr(exc)
    # Heavy-atom contacts for the top pose.
    protein_lines = [line for line in (RAW / f'{entry_id}.pdb').read_text().splitlines() if line.startswith('ATOM  ') and line[76:78].strip() != 'H']
    protein_coords = np.array([[float(line[30:38]), float(line[38:46]), float(line[46:54])] for line in protein_lines])
    contact_distances = np.linalg.norm(top_coords[:, None, :] - protein_coords[None, :, :], axis=2)
    contacts = set()
    for ligand_index, protein_index in zip(*np.where(contact_distances < 3.5)):
        line = protein_lines[protein_index]
        contacts.add(f'{line[17:20].strip()}{line[22:26].strip()}')
    result['protein_heavy_atom_contacts_under_3_5A'] = sorted(contacts)
    results.append(result)

(ROOT / 'results/docking_results.json').write_text(json.dumps(results, indent=2) + '\n')
for result in results:
    print(json.dumps(result))

# Drug identity derived from the deposited chemical-component SDF.
bar = Chem.SDMolSupplier(str(RAW / '3JW_ideal.sdf'), removeHs=True)[0]
identity = {
    'source': 'https://files.rcsb.org/ligands/download/3JW_ideal.sdf',
    'name': bar.GetProp('_Name') if bar.HasProp('_Name') else None,
    'smiles': Chem.MolToSmiles(bar),
    'formula': Chem.rdMolDescriptors.CalcMolFormula(bar),
    'exact_mass': Chem.rdMolDescriptors.CalcExactMolWt(bar),
    'average_mass': Chem.rdMolDescriptors.CalcMolWt(bar),
    'heavy_atom_count': bar.GetNumHeavyAtoms(),
}
(ROOT / 'results/baricitinib_identity.json').write_text(json.dumps(identity, indent=2) + '\n')
print('BARICITINIB IDENTITY', json.dumps(identity))
