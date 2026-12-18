#!/usr/bin/env python3
from pathlib import Path
import hashlib
import math
import subprocess
import sys

import gemmi

ROOT = Path('/app')
RAW = ROOT / 'data/raw'
ANALYSIS = ROOT / 'analysis'

for script in ['response_gate_checks.py', 'audit_results.py']:
    subprocess.run([sys.executable, str(ANALYSIS / script)], check=True)


def loaded_model(pdb):
    structure = gemmi.read_structure(str(RAW / f'{pdb}.cif'))
    structure.setup_entities()
    return structure[0]


def apo_comparison(control_pdb):
    reference = loaded_model('3S5Y')
    control = loaded_model(control_pdb)
    reference_positions = {}
    control_positions = {}
    for residue in reference['A']:
        if residue.entity_type.name != 'Polymer':
            continue
        atom = residue.find_atom('CA', '*')
        other = next((r for r in control['A'] if r.seqid.num == residue.seqid.num), None)
        other_atom = other.find_atom('CA', '*') if other else None
        if atom and other_atom:
            reference_positions[residue.seqid.num] = atom.pos
            control_positions[residue.seqid.num] = other_atom.pos
    positions = sorted(reference_positions)
    fit = gemmi.superpose_positions([reference_positions[n] for n in positions], [control_positions[n] for n in positions])
    transformed = {n: fit.transform.apply(control_positions[n]) for n in positions}
    pocket = [47, 92, 93, 134, 142, 143, 168, 170, 203, 206, 207, 227, 231, 266, 267]

    def rmsd(subset):
        return math.sqrt(sum((transformed[n] - reference_positions[n]).length() ** 2 for n in subset) / len(subset))

    reference_231 = next(r for r in reference['A'] if r.seqid.num == 231 and r.entity_type.name == 'Polymer')
    control_231 = next(r for r in control['A'] if r.seqid.num == 231 and r.entity_type.name == 'Polymer')
    reference_atoms = {a.name: a for a in reference_231}
    control_atoms = {a.name: a for a in control_231}
    metrics = {'other': control_pdb, 'global_CA_RMSD': fit.rmsd, 'pocket_CA_RMSD': rmsd([n for n in pocket if n in positions])}
    for atom in ['CA', 'OD1', 'OD2']:
        metrics[f'D231_{atom}_displacement'] = (fit.transform.apply(control_atoms[atom].pos) - reference_atoms[atom].pos).length()
    print('apo structural comparison', metrics)
    return metrics


gxn = apo_comparison('3GXN')
hg2 = apo_comparison('3HG2')
assert round(gxn['global_CA_RMSD'], 3) == 0.436
assert round(gxn['pocket_CA_RMSD'], 3) == 0.303
assert round(gxn['D231_CA_displacement'], 3) == 0.429
assert round(gxn['D231_OD1_displacement'], 3) == 1.329
assert round(gxn['D231_OD2_displacement'], 3) == 1.112
assert round(hg2['global_CA_RMSD'], 3) == 0.288
assert round(hg2['pocket_CA_RMSD'], 3) == 0.141
assert round(hg2['D231_OD1_displacement'], 3) == 0.234
assert round(hg2['D231_OD2_displacement'], 3) == 0.272

paths = [ROOT / 'proof/report.md', ROOT / 'proof/variant_map.svg', ROOT / 'proof/variant_map.png']
paths += sorted(ANALYSIS.glob('*.py'))
paths += sorted(RAW.glob('*'))
paths += sorted((ROOT / 'data/derived').glob('*'))
manifest = ANALYSIS / 'MANIFEST.sha256'
lines = []
for path in paths:
    if path.is_file():
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        lines.append(f'{digest}  {path.relative_to(ROOT)}')
manifest.write_text('\n'.join(lines) + '\n')
print('wrote', manifest.relative_to(ROOT), 'with', len(lines), 'file digests;', manifest.stat().st_size, 'bytes')
