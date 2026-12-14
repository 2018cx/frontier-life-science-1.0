import itertools
import json
import math
import pathlib

import gemmi
import numpy as np
import pandas as pd
from Bio import SeqIO
from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski, rdMolDescriptors
from scipy.spatial import cKDTree

ROOT = pathlib.Path('/app/analysis')
RAW = ROOT / 'raw'
RESULTS = ROOT / 'results'
STRUCTURES = ['4TLT', '3TCT', '6E6Z', '4HIS', '6E72', '6E74', '6E77', '8YQD']
RADII = {'H': 1.20, 'C': 1.70, 'N': 1.55, 'O': 1.52, 'F': 1.47,
         'P': 1.80, 'S': 1.80, 'CL': 1.75}
PROBE = 1.4


def assembly_model(pdb_id):
    structure = gemmi.read_structure(str(RAW / f'pdb_{pdb_id}.cif'))
    return gemmi.make_assembly(structure.assemblies[0], structure[0],
                               gemmi.HowToNameCopiedChain.AddNumber)


def coordinate_sequence_summary(pdb_id, mature):
    structure = gemmi.read_structure(str(RAW / f'pdb_{pdb_id}.cif'))
    chains = []
    for chain in structure[0]:
        residues = [residue for residue in chain if residue.het_flag == 'A']
        if not residues:
            continue
        compared = 0
        mismatches = []
        for residue in residues:
            position = residue.seqid.num
            if not 1 <= position <= len(mature):
                continue
            observed = gemmi.find_tabulated_residue(residue.name).one_letter_code.upper()
            reference = mature[position - 1]
            compared += 1
            if observed != reference:
                mismatches.append({'mature_position': position, 'reference': reference,
                                   'observed': observed, 'residue_name': residue.name})
        chains.append({'chain': chain.name, 'compared_residues': compared,
                       'first_residue': residues[0].seqid.num,
                       'last_residue': residues[-1].seqid.num,
                       'mismatches': mismatches})
    unique = []
    for chain in chains:
        key = (chain['compared_residues'], tuple(
            (item['mature_position'], item['reference'], item['observed'])
            for item in chain['mismatches']))
        if key not in unique:
            unique.append(key)
    return {'chains': chains, 'unique_mismatch_patterns': [
        {'compared_residues': key[0], 'mismatches': [
            {'mature_position': position, 'reference': reference, 'observed': observed}
            for position, reference, observed in key[1]]}
        for key in unique]}


def atoms_for_chain(chain, protein_only=True):
    atoms = []
    for residue in chain:
        if protein_only and residue.het_flag != 'A':
            continue
        if not protein_only and residue.name != '3MI':
            continue
        atom_groups = {}
        for atom in residue:
            atom_groups.setdefault(atom.name, []).append(atom)
        for atom in sorted((max(group, key=lambda item: (item.altloc == '\0', item.occ))
                            for group in atom_groups.values()), key=lambda item: item.name):
            if atom.element.name in {'H', 'D'}:
                continue
            atoms.append({'chain': chain.name, 'residue': residue.seqid.num,
                          'resname': residue.name, 'atom': atom.name,
                          'element': atom.element.name.upper(),
                          'xyz': np.array([atom.pos.x, atom.pos.y, atom.pos.z])})
    return atoms


def sasa(atoms, n_points=160):
    if not atoms:
        return 0.0
    coords = np.array([atom['xyz'] for atom in atoms])
    radii = np.array([RADII.get(atom['element'], 1.70) for atom in atoms])
    tree = cKDTree(coords)
    indices = np.arange(n_points, dtype=float) + 0.5
    z = 1 - 2 * indices / n_points
    phi = math.pi * (3 - math.sqrt(5)) * indices
    directions = np.column_stack([np.sqrt(1 - z * z) * np.cos(phi),
                                  np.sqrt(1 - z * z) * np.sin(phi), z])
    total = 0.0
    for index, (center, radius) in enumerate(zip(coords, radii)):
        reach = radius + PROBE + max(radii) + PROBE
        candidates = np.array(tree.query_ball_point(center, reach), dtype=int)
        candidates = candidates[candidates != index]
        points = center + (radius + PROBE) * directions
        if len(candidates):
            distances = np.linalg.norm(points[:, None, :] - coords[candidates][None, :, :], axis=2)
            buried = np.any(distances < (radii[candidates][None, :] + PROBE), axis=1)
            accessible = (~buried).sum()
        else:
            accessible = n_points
        total += 4 * math.pi * (radius + PROBE) ** 2 * accessible / n_points
    return float(total)


def residue_contacts(protein_atoms, ligand_atoms, cutoff=4.0):
    protein_coords = np.array([atom['xyz'] for atom in protein_atoms])
    ligand_coords = np.array([atom['xyz'] for atom in ligand_atoms])
    neighbors = cKDTree(protein_coords).query_ball_tree(cKDTree(ligand_coords), cutoff)
    contacts = {}
    for protein_index, ligand_indices in enumerate(neighbors):
        if not ligand_indices:
            continue
        atom = protein_atoms[protein_index]
        distance = min(float(np.linalg.norm(atom['xyz'] - ligand_coords[j])) for j in ligand_indices)
        key = (atom['residue'], atom['resname'])
        contacts[key] = min(contacts.get(key, float('inf')), distance)
    return contacts


def kabsch(reference, moving):
    reference_center = reference.mean(axis=0)
    moving_center = moving.mean(axis=0)
    covariance = (moving - moving_center).T @ (reference - reference_center)
    left, _, right = np.linalg.svd(covariance)
    correction = np.eye(3)
    correction[2, 2] = np.sign(np.linalg.det(left @ right))
    rotation = left @ correction @ right
    return rotation, moving_center, reference_center


def main():
    precursor = str(next(SeqIO.parse(RAW / 'uniprot_P02766.fasta', 'fasta')).seq)
    mature = precursor[20:]
    chem = json.loads((RAW / 'chemcomp_3MI.json').read_text())
    smiles = chem['rcsb_chem_comp_descriptor']['SMILES']
    molecule = Chem.MolFromSmiles(smiles)
    chemical_summary = {
        'comp_id': chem['chem_comp']['id'], 'name': chem['chem_comp']['name'],
        'formula': chem['chem_comp']['formula'],
        'formula_weight': chem['chem_comp']['formula_weight'],
        'smiles': smiles, 'inchikey': chem['rcsb_chem_comp_descriptor']['InChIKey'],
        'rdkit_formula': rdMolDescriptors.CalcMolFormula(molecule),
        'rdkit_exact_mass': Descriptors.ExactMolWt(molecule),
        'rdkit_hbd': Lipinski.NumHDonors(molecule),
        'rdkit_hba': Lipinski.NumHAcceptors(molecule),
        'rdkit_logp': Descriptors.MolLogP(molecule),
    }

    rows = []
    structure_atoms = {}
    reference_chain = None
    reference_contacts = None
    reference_ligand = None
    for pdb_id in STRUCTURES:
        model = assembly_model(pdb_id)
        protein_chains = {}
        ligand_chains = {}
        for chain in model:
            protein = atoms_for_chain(chain, True)
            ligand = atoms_for_chain(chain, False)
            if protein:
                protein_chains[chain.name] = protein
            if ligand:
                ligand_chains[chain.name] = ligand
        protein_atoms = list(itertools.chain.from_iterable(protein_chains.values()))
        ligand_atoms = list(itertools.chain.from_iterable(ligand_chains.values()))
        complex_atoms = protein_atoms + ligand_atoms
        protein_complex_sasa = sasa(protein_atoms)
        chain_sasa_sum = sum(sasa(atoms) for atoms in protein_chains.values())
        tetramer_bsa = chain_sasa_sum - protein_complex_sasa
        ligand_bsa = sasa(ligand_atoms) - sasa(complex_atoms) + protein_complex_sasa
        for chain_name, ligand in ligand_chains.items():
            contacts = residue_contacts(protein_chains[chain_name], ligand)
            contact_labels = sorted({f'{resname}{number}' for number, resname in contacts})
            rows.append({'pdb_id': pdb_id, 'chain': chain_name, 'ligand_atoms': len(ligand),
                         'n_contact_residues_4A': len(contacts), 'contact_residues_4A': '|'.join(contact_labels),
                         'ligand_sasa_A2': sasa(ligand)})
            if pdb_id == '3TCT' and chain_name == sorted(protein_chains)[0]:
                reference_chain = protein_chains[chain_name]
                reference_contacts = set(contacts)
                reference_ligand = {atom['atom']: atom['xyz'] for atom in ligand}
        structure_atoms[pdb_id] = {'protein_chains': protein_chains, 'ligand_chains': ligand_chains}
        rows.append({'pdb_id': pdb_id, 'chain': 'ASSEMBLY', 'protein_chains': len(protein_chains),
                     'ligand_residues': len(ligand_chains), 'protein_atoms': len(protein_atoms),
                     'ligand_atoms_total': len(ligand_atoms), 'assembly_bsa_A2': tetramer_bsa,
                     'total_ligand_buried_sasa_A2': sasa(ligand_atoms) - sasa(complex_atoms) + protein_complex_sasa,
                     'protein_complex_sasa_A2': protein_complex_sasa})

    alignment_rows = []
    reference_by_residue = {atom['residue']: atom['xyz'] for atom in reference_chain if atom['atom'] == 'CA'}
    for pdb_id in STRUCTURES:
        for chain_name, protein in structure_atoms[pdb_id]['protein_chains'].items():
            moving_by_residue = {atom['residue']: atom['xyz'] for atom in protein if atom['atom'] == 'CA'}
            common = sorted(set(reference_by_residue) & set(moving_by_residue))
            if len(common) < 50 or chain_name not in structure_atoms[pdb_id]['ligand_chains']:
                continue
            reference_coords = np.array([reference_by_residue[number] for number in common])
            moving_coords = np.array([moving_by_residue[number] for number in common])
            rotation, moving_center, reference_center = kabsch(reference_coords, moving_coords)
            rmsd_ca = float(np.sqrt(np.mean(np.sum(((moving_coords - moving_center) @ rotation
                                                     + reference_center - reference_coords) ** 2, axis=1))))
            ligand = structure_atoms[pdb_id]['ligand_chains'][chain_name]
            transformed = {}
            for atom in ligand:
                transformed[atom['atom']] = (atom['xyz'] - moving_center) @ rotation + reference_center
            shared_atoms = sorted(set(transformed) & set(reference_ligand))
            ligand_rmsd = float(np.sqrt(np.mean([np.sum((transformed[name] - reference_ligand[name]) ** 2)
                                                 for name in shared_atoms])))
            contacts = residue_contacts(protein, ligand)
            overlap = len(set(contacts) & reference_contacts) / len(set(contacts) | reference_contacts)
            alignment_rows.append({'pdb_id': pdb_id, 'chain': chain_name, 'common_ca': len(common),
                                   'ca_rmsd_to_3TCT_A': rmsd_ca, 'shared_ligand_atoms': len(shared_atoms),
                                   'ligand_rmsd_to_3TCT_A': ligand_rmsd,
                                   'contact_jaccard_to_3TCT_A': overlap})

    pd.DataFrame(rows).to_csv(RESULTS / 'structure_contacts_sasa.tsv', sep='\t', index=False)
    pd.DataFrame(alignment_rows).to_csv(RESULTS / 'structure_alignment.tsv', sep='\t', index=False)
    occupied = [row for row in rows if 'contact_residues_4A' in row]
    contact_sets = [set(row['contact_residues_4A'].split('|')) for row in occupied]
    contact_summary = {
        'n_occupied_sites': len(occupied),
        'intersection_all_sites': sorted(set.intersection(*contact_sets)),
        'union_all_sites': sorted(set.union(*contact_sets)),
        'union_by_structure': {
            pdb_id: sorted(set.union(*[set(row['contact_residues_4A'].split('|'))
                                       for row in occupied if row['pdb_id'] == pdb_id]))
            for pdb_id in STRUCTURES if any(row['pdb_id'] == pdb_id for row in occupied)},
        'jaccard_to_3TCT_by_structure': {
            pdb_id: [min(values), max(values)] for pdb_id in STRUCTURES
            if (values := [row['contact_jaccard_to_3TCT_A'] for row in alignment_rows
                           if row['pdb_id'] == pdb_id])},
    }
    summary = {'chemical_component_3MI': chemical_summary,
               'coordinate_sequence_identity': {
                   pdb_id: coordinate_sequence_summary(pdb_id, mature) for pdb_id in STRUCTURES},
               'structures': rows, 'alignments': alignment_rows,
               'contact_summary': contact_summary}
    (RESULTS / 'structure_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
