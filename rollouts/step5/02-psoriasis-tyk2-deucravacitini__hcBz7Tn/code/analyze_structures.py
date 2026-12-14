import json
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Align
from Bio.PDB import MMCIFParser, NeighborSearch
from Bio.SVDSuperimposer import SVDSuperimposer
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

ROOT = Path('/app/analysis')
STRUCTURES = ROOT / 'structures'


def heavy_smiles(molecule):
    molecule = Chem.Mol(molecule)
    for atom in molecule.GetAtoms():
        atom.SetIsotope(0)
    molecule = Chem.RemoveHs(molecule)
    Chem.SanitizeMol(molecule)
    return Chem.MolToSmiles(molecule, isomericSmiles=False)


def molecule_from_ccd(path):
    data = MMCIF2Dict(str(path))
    atom_fields = ['atom_id', 'type_symbol', 'charge', 'pdbx_aromatic_flag', 'model_Cartn_x', 'model_Cartn_y', 'model_Cartn_z']
    atom_columns = {field: data['_chem_comp_atom.' + field] for field in atom_fields}
    molecule = Chem.RWMol()
    conformer = Chem.Conformer(len(atom_columns['atom_id']))
    for index in range(len(atom_columns['atom_id'])):
        atom = Chem.Atom(atom_columns['type_symbol'][index])
        charge = atom_columns['charge'][index]
        atom.SetFormalCharge(int(float(charge)) if charge not in ['?', '.'] else 0)
        atom.SetIsAromatic(atom_columns['pdbx_aromatic_flag'][index].upper() == 'Y')
        atom.SetNoImplicit(True)
        molecule.AddAtom(atom)
        conformer.SetAtomPosition(index, (
            float(atom_columns['model_Cartn_x'][index]),
            float(atom_columns['model_Cartn_y'][index]),
            float(atom_columns['model_Cartn_z'][index]),
        ))
    molecule.AddConformer(conformer)
    bond_fields = ['atom_id_1', 'atom_id_2', 'value_order']
    bond_columns = {field: data['_chem_comp_bond.' + field] for field in bond_fields}
    atom_indices = {atom_id: index for index, atom_id in enumerate(atom_columns['atom_id'])}
    order_map = {'SING': Chem.BondType.SINGLE, 'DOUB': Chem.BondType.DOUBLE, 'TRIP': Chem.BondType.TRIPLE, 'AROM': Chem.BondType.AROMATIC}
    for index in range(len(bond_columns['atom_id_1'])):
        first = atom_indices[bond_columns['atom_id_1'][index]]
        second = atom_indices[bond_columns['atom_id_2'][index]]
        molecule.AddBond(first, second, order_map.get(bond_columns['value_order'][index].upper(), Chem.BondType.SINGLE))
    result = molecule.GetMol()
    Chem.SanitizeMol(result)
    return result


def contact_table(model, protein_chain, ligand_residue, radius=4.0):
    protein_atoms = [atom for atom in protein_chain.get_atoms() if atom.element != 'H' and atom.get_parent().id[0] == ' ']
    ligand = [atom for atom in ligand_residue if atom.element != 'H']
    neighbor_search = NeighborSearch(protein_atoms)
    rows = []
    for ligand_atom in ligand:
        for protein_atom in neighbor_search.search(ligand_atom.coord, radius, level='A'):
            distance = float(np.linalg.norm(ligand_atom.coord - protein_atom.coord))
            if distance <= radius:
                rows.append({
                    'ligand_atom': ligand_atom.name,
                    'protein_residue': protein_atom.get_parent().id[1],
                    'protein_resname': protein_atom.get_parent().resname,
                    'protein_atom': protein_atom.name,
                    'distance_A': distance,
                })
    return pd.DataFrame(rows)


def hydrogen_bonds(model, protein_chain, ligand_residue):
    all_atoms = [atom for atom in model.get_atoms() if atom.element != 'H']
    hydrogen_atoms = [atom for atom in model.get_atoms() if atom.element == 'H']
    neighbor_search = NeighborSearch(all_atoms)
    protein_ids = {id(atom) for atom in protein_chain.get_atoms() if atom.element != 'H' and atom.get_parent().id[0] == ' '}
    ligand_ids = {id(atom) for atom in ligand_residue}
    rows = []
    for hydrogen in hydrogen_atoms:
        for donor in neighbor_search.search(hydrogen.coord, 1.25, level='A'):
            if donor.element not in {'N', 'O', 'S'}:
                continue
            donor_is_protein = id(donor) in protein_ids
            donor_is_ligand = id(donor) in ligand_ids
            if not (donor_is_protein or donor_is_ligand):
                continue
            for acceptor in neighbor_search.search(hydrogen.coord, 3.5, level='A'):
                if acceptor.element not in {'N', 'O', 'S'}:
                    continue
                acceptor_is_protein = id(acceptor) in protein_ids
                acceptor_is_ligand = id(acceptor) in ligand_ids
                if donor_is_protein == acceptor_is_protein:
                    continue
                donor_acceptor_distance = float(np.linalg.norm(donor.coord - acceptor.coord))
                if donor_acceptor_distance > 4.0:
                    continue
                donor_vector = donor.coord - hydrogen.coord
                acceptor_vector = acceptor.coord - hydrogen.coord
                cosine = np.dot(donor_vector, acceptor_vector) / (np.linalg.norm(donor_vector) * np.linalg.norm(acceptor_vector))
                angle = float(np.degrees(np.arccos(np.clip(cosine, -1, 1))))
                if angle < 120:
                    continue
                rows.append({
                    'direction': 'protein_to_ligand' if donor_is_protein else 'ligand_to_protein',
                    'donor_residue': donor.get_parent().resname,
                    'donor_residue_number': donor.get_parent().id[1],
                    'donor_atom': donor.name,
                    'hydrogen': hydrogen.name,
                    'acceptor_residue': acceptor.get_parent().resname,
                    'acceptor_residue_number': acceptor.get_parent().id[1],
                    'acceptor_atom': acceptor.name,
                    'donor_acceptor_A': donor_acceptor_distance,
                    'D_H_A_angle_deg': angle,
                })
    return pd.DataFrame(rows)


def sequence_mapping(reference, query):
    aligner = Align.PairwiseAligner()
    aligner.mode = 'global'
    aligner.substitution_matrix = Align.substitution_matrices.load('BLOSUM62')
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    alignment = aligner.align(reference, query)[0]
    mapping = {}
    for reference_block, query_block in zip(*alignment.aligned):
        for offset in range(reference_block[1] - reference_block[0]):
            mapping[int(reference_block[0] + offset + 1)] = int(query_block[0] + offset + 1)
    return mapping


def main():
    identity = json.loads((ROOT / 'deucravacitinib_identity.json').read_text())['molecules'][0]
    drug = Chem.MolFromMolFile(str(ROOT / 'deucravacitinib_identity.mol'), removeHs=False)
    ligand = molecule_from_ccd(STRUCTURES / 'LB7_chem_comp.cif')
    identity_result = {
        'drug_name': identity['pref_name'],
        'drug_inchi_key': identity['molecule_structures']['standard_inchi_key'],
        'drug_smiles': identity['molecule_structures']['canonical_smiles'],
        'drug_heavy_atom_count': drug.GetNumHeavyAtoms(),
        'drug_formula_separate_isotopes': rdMolDescriptors.CalcMolFormula(drug, separateIsotopes=True),
        'pdb_LB7_formula': 'C20 H22 N8 O3',
        'drug_heavy_atom_smiles': heavy_smiles(drug),
        'pdb_LB7_heavy_atom_smiles': heavy_smiles(ligand),
        'heavy_atom_graphs_identical': heavy_smiles(drug) == heavy_smiles(ligand),
    }
    (ROOT / 'structure_identity.json').write_text(json.dumps(identity_result, indent=2) + '\n')
    print(json.dumps(identity_result, indent=2))

    parser = MMCIFParser(QUIET=True)
    model = parser.get_structure('6NZP', str(STRUCTURES / '6NZP.cif'))[0]
    protein_chain = model['A']
    ligand_residue = next(residue for residue in protein_chain if residue.resname == 'LB7')
    contacts = contact_table(model, protein_chain, ligand_residue)
    contacts.to_csv(ROOT / '6NZP_LB7_contacts.tsv', sep='\t', index=False)
    residue_contacts = contacts.groupby(['protein_residue', 'protein_resname'], as_index=False).agg(
        minimum_distance_A=('distance_A', 'min'), atom_pairs=('distance_A', 'size')
    ).sort_values('minimum_distance_A')
    residue_contacts.to_csv(ROOT / '6NZP_LB7_residue_contacts.tsv', sep='\t', index=False)
    hbonds = hydrogen_bonds(model, protein_chain, ligand_residue)
    hbonds.to_csv(ROOT / '6NZP_LB7_hydrogen_bonds.tsv', sep='\t', index=False)
    print('\n6NZP contact summary:', len(contacts), 'atom pairs,', len(residue_contacts), 'residues,', len(hbonds), 'geometric H-bonds')
    print(residue_contacts.to_string(index=False))
    print(hbonds.to_string(index=False))

    protein_chain_b = model['B']
    ligand_residue_b = next(residue for residue in protein_chain_b if residue.resname == 'LB7')
    contacts_b = contact_table(model, protein_chain_b, ligand_residue_b)
    contacts_b.to_csv(ROOT / '6NZP_LB7_chainB_contacts.tsv', sep='\t', index=False)
    residue_contacts_b = contacts_b.groupby(['protein_residue', 'protein_resname'], as_index=False).agg(
        minimum_distance_A=('distance_A', 'min'), atom_pairs=('distance_A', 'size')
    ).sort_values('minimum_distance_A')
    residue_contacts_b.to_csv(ROOT / '6NZP_LB7_chainB_residue_contacts.tsv', sep='\t', index=False)
    hbonds_b = hydrogen_bonds(model, protein_chain_b, ligand_residue_b)
    hbonds_b.to_csv(ROOT / '6NZP_LB7_chainB_hydrogen_bonds.tsv', sep='\t', index=False)
    contact_set_a = set(residue_contacts.protein_residue)
    contact_set_b = set(residue_contacts_b.protein_residue)
    shared_distances = residue_contacts.merge(residue_contacts_b, on=['protein_residue', 'protein_resname'], suffixes=('_A', '_B'))
    chain_comparison = {
        'chainA_contact_residues': len(contact_set_a),
        'chainB_contact_residues': len(contact_set_b),
        'shared_contact_residues': len(contact_set_a & contact_set_b),
        'contact_set_jaccard': len(contact_set_a & contact_set_b) / len(contact_set_a | contact_set_b),
        'minimum_distance_pearson_r': float(shared_distances.minimum_distance_A_A.corr(shared_distances.minimum_distance_A_B)),
        'chainA_geometric_hydrogen_bonds': len(hbonds),
        'chainB_geometric_hydrogen_bonds': len(hbonds_b),
    }
    (ROOT / '6NZP_chain_comparison.json').write_text(json.dumps(chain_comparison, indent=2) + '\n')
    print('\nChain comparison:', json.dumps(chain_comparison, indent=2))
    print(residue_contacts_b.to_string(index=False))
    print(hbonds_b.to_string(index=False))

    model_4oli = parser.get_structure('4OLI', str(STRUCTURES / '4OLI.cif'))[0]
    ligand_4oli = next(residue for chain in model_4oli for residue in chain if residue.resname == '2TT' and residue.id[1] == 1202)
    chain_4oli = ligand_4oli.get_parent()
    contacts_4oli = contact_table(model_4oli, chain_4oli, ligand_4oli)
    contacts_4oli.to_csv(ROOT / '4OLI_2TT_contacts.tsv', sep='\t', index=False)
    residues_4oli = contacts_4oli.groupby(['protein_residue', 'protein_resname'], as_index=False).agg(
        minimum_distance_A=('distance_A', 'min'), atom_pairs=('distance_A', 'size')
    ).sort_values('minimum_distance_A')
    residues_4oli.to_csv(ROOT / '4OLI_2TT_residue_contacts.tsv', sep='\t', index=False)
    print('\n4OLI ligand-1202 catalytic-site contact summary:', len(residues_4oli), 'residues')
    print(residues_4oli.to_string(index=False))

    common_residues = [residue.id[1] for residue in protein_chain if residue.id[0] == ' ' and residue.id[1] in chain_4oli and 'CA' in residue and 'CA' in chain_4oli[residue.id[1]]]
    fixed = np.array([chain_4oli[residue_id]['CA'].coord for residue_id in common_residues])
    moving = np.array([protein_chain[residue_id]['CA'].coord for residue_id in common_residues])
    superimposer = SVDSuperimposer()
    superimposer.set(fixed, moving)
    superimposer.run()
    rotation, translation = superimposer.get_rotran()
    transformed_ligand = np.array([atom.coord.dot(rotation) + translation for atom in ligand_residue if atom.element != 'H'])
    ligand_4oli_coordinates = np.array([atom.coord for atom in ligand_4oli if atom.element != 'H'])
    superposition = {
        'common_CA_residues': len(common_residues),
        'RMSD_A': float(superimposer.get_rms()),
        'LB7_to_2TT_center_distance_A': float(np.linalg.norm(transformed_ligand.mean(axis=0) - ligand_4oli_coordinates.mean(axis=0))),
        'LB7_to_2TT_minimum_atom_distance_A': float(np.min(np.linalg.norm(transformed_ligand[:, None, :] - ligand_4oli_coordinates[None, :, :], axis=2))),
    }
    (ROOT / 'structure_superposition.json').write_text(json.dumps(superposition, indent=2) + '\n')
    print('\nSite separation:', json.dumps(superposition, indent=2))

    uniprot = json.loads((ROOT / 'uniprot_P29597.json').read_text())
    tyk2_sequence = uniprot['sequence']['value']
    pocket_residues = sorted(set(residue_contacts.protein_residue.tolist()))
    comparisons = {}
    for gene, accession in [('TYK2', 'P29597'), ('JAK1', 'P23458'), ('JAK2', 'O60674'), ('JAK3', 'P52333')]:
        fasta_path = ROOT / ('TYK2_P29597.fasta' if gene == 'TYK2' else f'{gene}_{accession}.fasta')
        sequence = ''.join(fasta_path.read_text().splitlines()[1:])
        mapping = sequence_mapping(tyk2_sequence, sequence)
        rows = []
        for position in pocket_residues:
            query_position = mapping.get(position)
            rows.append({
                'TYK2_position': position,
                'TYK2_residue': tyk2_sequence[position - 1],
                'gene': gene,
                'gene_position': query_position,
                'gene_residue': sequence[query_position - 1] if query_position else None,
                'identical': tyk2_sequence[position - 1] == sequence[query_position - 1] if query_position else False,
            })
        table = pd.DataFrame(rows)
        table.to_csv(ROOT / f'{gene}_pocket_sequence_comparison.tsv', sep='\t', index=False)
        comparisons[gene] = {
            'pocket_positions_mapped': int(table.gene_position.notna().sum()),
            'pocket_residues_identical': int(table.identical.sum()),
            'pocket_identity_percent': float(100 * table.identical.sum() / len(table)),
            'JH2_region_identity_percent': float(100 * np.mean([tyk2_sequence[index - 1] == sequence[mapping[index] - 1] for index in range(580, 870) if index in mapping])),
        }
        print('\n', gene, comparisons[gene])
        print(table.to_string(index=False))
    (ROOT / 'pocket_conservation.json').write_text(json.dumps(comparisons, indent=2) + '\n')

    variant_residue = chain_4oli[(' ', 1104, ' ')]
    catalytic_ligand_coordinates = np.array([atom.coord for atom in ligand_4oli if atom.element != 'H'])
    variant_sidechain_atoms = [atom for atom in variant_residue if atom.element != 'H' and atom.name not in {'N', 'CA', 'C', 'O'}]
    variant_distance = {
        'P1104_CA_to_catalytic_ligand_center_A': float(np.linalg.norm(variant_residue['CA'].coord - catalytic_ligand_coordinates.mean(axis=0))),
        'P1104_sidechain_to_catalytic_ligand_minimum_A': float(min(np.linalg.norm(atom.coord - ligand_atom.coord) for atom in variant_sidechain_atoms for ligand_atom in ligand_4oli if ligand_atom.element != 'H')),
        'P1104_CA_to_R1027_CA_A': float(np.linalg.norm(variant_residue['CA'].coord - chain_4oli[(' ', 1027, ' ')]['CA'].coord)),
        'P1104_CA_to_D1041_CA_A': float(np.linalg.norm(variant_residue['CA'].coord - chain_4oli[(' ', 1041, ' ')]['CA'].coord)),
    }
    (ROOT / 'variant_structure_distances.json').write_text(json.dumps(variant_distance, indent=2) + '\n')
    print('\nVariant structure distances:', json.dumps(variant_distance, indent=2))

    domain_evidence = {
        'structure_6NZP_residue_range': [580, 869],
        'P1104_in_structure_6NZP': any(residue.id[1] == 1104 for residue in protein_chain),
        'P1104_within_UniProt_feature_897_1176': 897 <= 1104 <= 1176,
        'UniProt_features': [feature for feature in uniprot['features'] if feature.get('type') in {'Domain', 'Active site', 'Binding site', 'Natural variant'} and (feature.get('location', {}).get('start', {}).get('value', 0) <= 1104 <= feature.get('location', {}).get('end', {}).get('value', 99999))],
    }
    (ROOT / 'domain_evidence.json').write_text(json.dumps(domain_evidence, indent=2) + '\n')
    print('\nDomain evidence:', json.dumps(domain_evidence, indent=2))


if __name__ == '__main__':
    main()
