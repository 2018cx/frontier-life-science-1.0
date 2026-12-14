import json

import numpy as np
import pandas as pd
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.Superimposer import SVDSuperimposer
from Bio.PDB.SASA import ShrakeRupley

from common import LOGS, PROCESSED, RAW, TABLES

parser = MMCIFParser(QUIET=True)
tyk2_structure = parser.get_structure('6NZP', RAW / 'rcsb' / '6NZP.cif')
tyk2_model = next(tyk2_structure.get_models())

uniprot_files = {'TYK2': 'TYK2', 'JAK1': 'JAK1', 'JAK2': 'JAK2', 'JAK3': 'JAK3'}
sequences = {}
domains = {'TYK2': (589, 875), 'JAK1': (583, 855), 'JAK2': (545, 809), 'JAK3': (521, 781)}
for name, filename in uniprot_files.items():
    record = json.load(open(RAW / f'uniProt_{filename}.json'))
    sequences[name] = record['sequence']['value']

aligner = PairwiseAligner()
aligner.substitution_matrix = substitution_matrices.load('BLOSUM62')
aligner.open_gap_score = -10
aligner.extend_gap_score = -0.5

def alignment_map(reference, target):
    alignment = aligner.align(reference, target)[0]
    mapping = {}
    for (ref_start, ref_end), (target_start, target_end) in zip(*alignment.aligned):
        for offset in range(ref_end - ref_start):
            mapping[ref_start + offset] = target_start + offset
    return mapping

domain_maps = {}
for name in ['JAK1', 'JAK2', 'JAK3']:
    tyk2_domain = sequences['TYK2'][domains['TYK2'][0] - 1:domains['TYK2'][1]]
    target_domain = sequences[name][domains[name][0] - 1:domains[name][1]]
    relative = alignment_map(tyk2_domain, target_domain)
    domain_maps[name] = {
        domains['TYK2'][0] + ref: domains[name][0] + target
        for ref, target in relative.items()
    }

contact_rows = []
pocket_residues = set()
ligand_atoms_by_chain = {}
for chain in tyk2_model:
    ligands = [residue for residue in chain if residue.resname == 'LB7']
    if not ligands:
        continue
    ligand = ligands[0]
    ligand_atoms = [atom for atom in ligand if atom.element != 'H']
    ligand_atoms_by_chain[chain.id] = np.array([atom.coord for atom in ligand_atoms])
    for residue in chain:
        if residue.resname == 'LB7' or residue.id[0] != ' ':
            continue
        distances = []
        for atom in residue:
            if atom.element == 'H':
                continue
            distances.extend(np.linalg.norm(ligand_atoms_by_chain[chain.id] - atom.coord, axis=1))
        minimum = float(np.min(distances))
        if minimum <= 4.5:
            pocket_residues.add(residue.id[1])
            contact_rows.append({'chain': chain.id, 'resnum': residue.id[1], 'resname': residue.resname, 'min_distance_A': minimum})

contacts = pd.DataFrame(contact_rows)
contacts.to_csv(TABLES / 'tyk2_lb7_contacts.tsv', sep='\t', index=False)

sasa_rows = []
for chain_id in ligand_atoms_by_chain:
    chain = tyk2_model[chain_id]
    ligand = next(residue for residue in chain if residue.resname == 'LB7')
    complex_sasa = ShrakeRupley(n_points=1000, probe_radius=1.4)
    complex_sasa_calculator = complex_sasa
    complex_sasa_calculator.compute(tyk2_structure)
    ligand_complex_sasa = sum(atom.sasa for atom in ligand if atom.element != 'H')
    from Bio.PDB.Atom import Atom
    from Bio.PDB.Chain import Chain
    from Bio.PDB.Model import Model
    from Bio.PDB.Residue import Residue
    from Bio.PDB.Structure import Structure
    isolated = Structure('isolated')
    isolated_model = Model(0)
    isolated_chain = Chain('X')
    isolated_residue = Residue(('H_LB7', 901, ' '), 'LB7', '')
    for atom in ligand:
        if atom.element != 'H':
            isolated_residue.add(Atom(atom.name, atom.coord.copy(), atom.bfactor, atom.occupancy, atom.altloc, atom.fullname, atom.serial_number, element=atom.element))
    isolated_chain.add(isolated_residue)
    isolated_model.add(isolated_chain)
    isolated.add(isolated_model)
    isolated_sasa = ShrakeRupley(n_points=1000, probe_radius=1.4)
    isolated_sasa.compute(isolated)
    ligand_isolated_sasa = sum(atom.sasa for atom in isolated_residue)
    sasa_rows.append({'chain': chain_id, 'ligand_isolated_sasa_A2': ligand_isolated_sasa, 'ligand_complex_sasa_A2': ligand_complex_sasa, 'buried_sasa_A2': ligand_isolated_sasa - ligand_complex_sasa})

pd.DataFrame(sasa_rows).to_csv(TABLES / 'tyk2_lb7_sasa.tsv', sep='\t', index=False)

target_structures = {
    'JAK1': parser.get_structure('4L00', RAW / 'rcsb' / '4L00.cif'),
    'JAK2': parser.get_structure('4FVP', RAW / 'rcsb' / '4FVP.cif'),
    'JAK3': PDBParser(QUIET=True).get_structure('AF-P52333-F1-model_v6', RAW / 'rcsb' / 'AF-P52333-F1-model_v6.pdb'),
}

transfer_rows = []
pocket_comparison_rows = []
for name, structure in target_structures.items():
    target_model = next(structure.get_models())
    target_chain = max(target_model, key=lambda chain: sum(1 for residue in chain if residue.id[0] == ' '))
    mapping = domain_maps[name]
    for tyk2_chain_id in ['A', 'B']:
        tyk2_chain = tyk2_model[tyk2_chain_id]
        equivalent = []
        for tyk2_resnum, target_resnum in mapping.items():
            if (' ', tyk2_resnum, ' ') not in tyk2_chain or (' ', target_resnum, ' ') not in target_chain:
                continue
            tyk2_residue = tyk2_chain[(' ', tyk2_resnum, ' ')]
            target_residue = target_chain[(' ', target_resnum, ' ')]
            if 'CA' not in tyk2_residue or 'CA' not in target_residue:
                continue
            if name == 'JAK3' and target_residue['CA'].bfactor < 70:
                continue
            equivalent.append((tyk2_residue['CA'].coord, target_residue['CA'].coord, tyk2_resnum, target_resnum))
        if len(equivalent) < 50:
            continue
        fixed = np.array([item[0] for item in equivalent])
        moving = np.array([item[1] for item in equivalent])
        superimposer = SVDSuperimposer()
        superimposer.set(fixed, moving)
        superimposer.run()
        rmsd = float(superimposer.get_rms())
        rotation, translation = superimposer.get_rotran()
        transformed_ligand = (ligand_atoms_by_chain[tyk2_chain_id] - translation) @ rotation.T
        target_atoms = [atom for residue in target_chain if residue.id[0] == ' ' for atom in residue if atom.element != 'H']
        minimum_distances = np.array([np.min(np.linalg.norm(np.array([atom.coord for atom in target_atoms]) - point, axis=1)) for point in transformed_ligand])
        transfer_rows.append({
            'target': name,
            'target_structure': structure.id,
            'tyk2_chain': tyk2_chain_id,
            'aligned_ca_atoms': len(equivalent),
            'ca_rmsd_A': rmsd,
            'transferred_ligand_min_distance_A': float(minimum_distances.min()),
            'ligand_atoms_below_2A': int(np.sum(minimum_distances < 2.0)),
            'ligand_atoms_below_2_5A': int(np.sum(minimum_distances < 2.5)),
            'ligand_heavy_atoms': len(transformed_ligand),
        })
        for tyk2_resnum in sorted(pocket_residues):
            if tyk2_resnum not in mapping or (' ', tyk2_resnum, ' ') not in tyk2_chain:
                continue
            target_resnum = mapping[tyk2_resnum]
            tyk2_residue = tyk2_chain[(' ', tyk2_resnum, ' ')]
            target_residue = target_chain[(' ', target_resnum, ' ')] if (' ', target_resnum, ' ') in target_chain else None
            tyk2_name = tyk2_residue.resname
            target_name = target_residue.resname if target_residue is not None else 'missing'
            pocket_comparison_rows.append({
                'target': name,
                'tyk2_chain': tyk2_chain_id,
                'tyk2_resnum': tyk2_resnum,
                'tyk2_resname': tyk2_name,
                'target_resnum': target_resnum,
                'target_resname': target_name,
                'identical': tyk2_name == target_name,
            })

pd.DataFrame(transfer_rows).to_csv(TABLES / 'jak_ligand_transfer.tsv', sep='\t', index=False)
pocket_comparison = pd.DataFrame(pocket_comparison_rows)
pocket_comparison.to_csv(TABLES / 'jak_pocket_sequence_comparison.tsv', sep='\t', index=False)
pocket_summary = (
    pocket_comparison.groupby(['target', 'tyk2_chain'])['identical']
    .agg(identical_residues='sum', pocket_residues='count', identity_fraction='mean')
    .reset_index()
)
pocket_summary.to_csv(TABLES / 'jak_pocket_sequence_summary.tsv', sep='\t', index=False)
transfer_summary = pd.DataFrame(transfer_rows).merge(
    pocket_summary, left_on=['target', 'tyk2_chain'], right_on=['target', 'tyk2_chain'], how='left'
)
transfer_summary.to_csv(TABLES / 'structure_selectivity_summary.tsv', sep='\t', index=False)

site_consistency = contacts.groupby(['resnum', 'resname'])['min_distance_A'].agg(['min', 'max', 'count']).reset_index()
site_consistency.to_csv(TABLES / 'tyk2_contact_site_consistency.tsv', sep='\t', index=False)

summary = {
    'pdb_entry': '6NZP',
    'resolution_A': 2.35,
    'ligand': 'LB7',
    'ligand_inchikey': 'BZZKEPGENYLQSC-UHFFFAOYSA-N',
    'complex_chains': sorted(ligand_atoms_by_chain),
    'pocket_residues_per_chain': contacts.groupby('chain')['resnum'].nunique().to_dict(),
    'pocket_residue_numbers': sorted(pocket_residues),
    'domain_ranges': domains,
}
with open(LOGS / 'structure_summary.json', 'w') as handle:
    json.dump(summary, handle, indent=2)

print(json.dumps(summary, indent=2))
print(contacts.sort_values(['chain', 'min_distance_A']).to_string(index=False))
print(pd.DataFrame(sasa_rows).to_string(index=False))
print(pd.DataFrame(transfer_rows).to_string(index=False))
print(pocket_comparison.groupby('target')['identical'].agg(['sum', 'count', 'mean']).to_string())
