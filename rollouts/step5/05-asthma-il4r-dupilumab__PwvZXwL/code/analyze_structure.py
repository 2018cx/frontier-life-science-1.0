import json
import itertools
from pathlib import Path

import numpy as np
from Bio import Align
from Bio.PDB import MMCIFParser, ShrakeRupley, Superimposer, Structure, Model
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

DATA = Path('/app/data')
OUT = Path('/app/analysis')
UNIPROT_ID = 'P24394'
CUTOFF = 4.5


def protein_residues(chain):
    residues = chain.get_residues() if hasattr(chain, 'get_residues') else [a.parent for a in chain.get_atoms()]
    return [r for r in residues if r.id[0] == ' ']


def atoms_of(residues):
    atoms = []
    for residue in residues:
        for atom in residue:
            if atom.element == 'H' or atom.element == 'D':
                continue
            if atom.is_disordered() and atom.get_altloc() not in ('A', ''):
                continue
            atoms.append(atom)
    return atoms


def coord_atoms(atoms):
    return np.asarray([a.coord for a in atoms], dtype=float)


def residue_sequence(residues):
    from Bio.Data.PDBData import protein_letters_3to1_extended
    return ''.join(protein_letters_3to1_extended.get(r.resname, 'X') for r in residues)


def map_to_uniprot(residues, uniprot_seq):
    aligner = Align.PairwiseAligner()
    aligner.mode = 'global'
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -5.0
    aligner.extend_gap_score = -0.5
    alignment = aligner.align(uniprot_seq, residue_sequence(residues))[0]
    mapping = {}
    for (u0, u1), (p0, p1) in zip(alignment.aligned[0], alignment.aligned[1]):
        for ui, pi in zip(range(u0, u1), range(p0, p1)):
            mapping[residues[pi].id] = ui + 1
    return mapping, alignment


def interface_stats(chain_a, chain_b, cutoff=CUTOFF):
    res_a, res_b = protein_residues(chain_a), protein_residues(chain_b)
    atoms_a, atoms_b = atoms_of(res_a), atoms_of(res_b)
    xyz_a, xyz_b = coord_atoms(atoms_a), coord_atoms(atoms_b)
    tree_b = cKDTree(xyz_b)
    neighbors = tree_b.query_ball_point(xyz_a, cutoff)
    atom_pairs = [(i, j) for i, js in enumerate(neighbors) for j in js]
    distances = [float(np.linalg.norm(xyz_a[i] - xyz_b[j])) for i, j in atom_pairs]
    res_a_contact = {atoms_a[i].parent.id for i, _ in atom_pairs}
    res_b_contact = {atoms_b[j].parent.id for i, j in atom_pairs}
    polar_elements = {'N', 'O', 'S'}
    polar_pairs = []
    for i, j in atom_pairs:
        a, b = atoms_a[i], atoms_b[j]
        if a.element in polar_elements and b.element in polar_elements:
            polar_pairs.append((a.parent.id, a.name, b.parent.id, b.name,
                                float(np.linalg.norm(a.coord - b.coord))))
    acidic = {'ASP': {'OD1', 'OD2'}, 'GLU': {'OE1', 'OE2'}}
    basic = {'LYS': {'NZ'}, 'ARG': {'NE', 'NH1', 'NH2'}, 'HIS': {'ND1', 'NE2'}}
    salt = []
    for i, j in atom_pairs:
        a, b = atoms_a[i], atoms_b[j]
        if ((a.parent.resname in acidic and a.name in acidic[a.parent.resname] and
             b.parent.resname in basic and b.name in basic[b.parent.resname]) or
            (b.parent.resname in acidic and b.name in acidic[b.parent.resname] and
             a.parent.resname in basic and a.name in basic[a.parent.resname])):
            salt.append((a.parent.id, a.name, b.parent.id, b.name,
                         float(np.linalg.norm(a.coord - b.coord))))
    salt_residue_pairs = sorted({(str(a[0]), str(a[2])) for a in salt})
    return {
        'cutoff_A': cutoff,
        'atom_pairs_within_cutoff': len(atom_pairs),
        'min_heavy_atom_distance_A': min(distances) if distances else None,
        'residues_A_contact': sorted(res_a_contact, key=str),
        'residues_B_contact': sorted(res_b_contact, key=str),
        'n_residues_A_contact': len(res_a_contact),
        'n_residues_B_contact': len(res_b_contact),
        'n_polar_atom_pairs': len(polar_pairs),
        'n_candidate_salt_bridge_residue_pairs': len(salt_residue_pairs),
        'candidate_salt_bridge_residue_pairs': salt_residue_pairs,
        'polar_pairs': polar_pairs,
        'salt_bridges': salt,
    }


def sasa_for_chains(chains, isolated=False, n_points=100):
    if isolated:
        target = Structure.Structure('isolated')
        model = Model.Model(0)
        target.add(model)
        selected = []
        for chain in chains:
            copied = chain.copy()
            model.add(copied)
            selected.append(copied)
    else:
        target = chains[0].parent
        selected = chains
    calc = ShrakeRupley(n_points=n_points, probe_radius=1.4)
    calc.compute(target, level='R')
    return {chain.id: {r.id: float(r.sasa) for r in protein_residues(chain)} for chain in selected}


def interface_bsa(chain_a, chains_b):
    isolated_a = sasa_for_chains([chain_a], isolated=True)[chain_a.id]
    isolated_b_by_chain = sasa_for_chains(chains_b, isolated=True)
    complex_a = sasa_for_chains([chain_a], isolated=False)[chain_a.id]
    complex_b_by_chain = sasa_for_chains(chains_b, isolated=False)
    isolated_b = {rid: value for chain_values in isolated_b_by_chain.values() for rid, value in chain_values.items()}
    complex_b = {rid: value for chain_values in complex_b_by_chain.values() for rid, value in chain_values.items()}
    delta_a = {k: isolated_a.get(k, 0.0) - complex_a.get(k, 0.0) for k in set(isolated_a) | set(complex_a)}
    delta_b = {k: isolated_b.get(k, 0.0) - complex_b.get(k, 0.0) for k in set(isolated_b) | set(complex_b)}
    return {
        'buried_surface_area_A2': 0.5 * (sum(delta_a.values()) + sum(delta_b.values())),
        'buried_on_A_A2': sum(delta_a.values()),
        'buried_on_B_A2': sum(delta_b.values()),
        'delta_sasa_A': {str(k): v for k, v in delta_a.items()},
        'delta_sasa_B': {str(k): v for k, v in delta_b.items()},
    }


def random_orientation_control(receptor_chain, antibody_chains, n=1000, cutoff=CUTOFF):
    rec_atoms = atoms_of(protein_residues(receptor_chain))
    ab_atoms = [a for chain in antibody_chains for a in atoms_of(protein_residues(chain))]
    rec_xyz = coord_atoms(rec_atoms)
    ab_xyz = coord_atoms(ab_atoms)
    rec_center = rec_xyz.mean(axis=0)
    ab_center = ab_xyz.mean(axis=0)
    tree = cKDTree(rec_xyz)
    counts = []
    minimum_distances = []
    for rotation in Rotation.random(n, random_state=20261210).as_matrix():
        rotated = (ab_xyz - ab_center) @ rotation.T + ab_center
        counts.append(sum(len(x) for x in tree.query_ball_point(rotated, cutoff)))
        minimum_distances.append(float(tree.query(rotated, k=1)[0].min()))
    allowed = [count for count, minimum in zip(counts, minimum_distances) if minimum >= 2.4]
    return {
        'n_random_orientations': n,
        'n_sterically_allowed_min_distance_ge_2_4A': len(allowed),
        'random_contact_count_median': float(np.median(counts)),
        'random_contact_count_95th_percentile': float(np.percentile(counts, 95)),
        'random_contact_count_max': int(max(counts)),
        'allowed_random_contact_count_median': float(np.median(allowed)) if allowed else None,
        'allowed_random_contact_count_95th_percentile': float(np.percentile(allowed, 95)) if allowed else None,
        'allowed_random_contact_count_max': int(max(allowed)) if allowed else None,
        'random_contact_counts': counts,
        'random_minimum_distances_A': minimum_distances,
    }


def load_structure(pdb_id):
    parser = MMCIFParser(QUIET=True)
    return parser.get_structure(pdb_id, str(DATA / f'{pdb_id}.cif'))[0]


def chain_by_entity(model, pdb_id, entity_id):
    d = MMCIF2Dict(str(DATA / f'{pdb_id}.cif'))
    idx = list(d['_entity_poly.entity_id']).index(str(entity_id))
    chain_id = d['_entity_poly.pdbx_strand_id'][idx].split(',')[0]
    return model[chain_id]


def transform_chain(chain, rot, tran):
    for atom in chain.get_atoms():
        atom.coord = rot @ atom.coord + tran


def min_interchain_distance(chains_a, chains_b):
    xyz_a = coord_atoms([a for c in chains_a for a in atoms_of(protein_residues(c))])
    xyz_b = coord_atoms([a for c in chains_b for a in atoms_of(protein_residues(c))])
    distances = cKDTree(xyz_b).query(xyz_a, k=1)[0]
    close_pairs = cKDTree(xyz_b).query_ball_point(xyz_a, 4.0)
    return {
        'min_heavy_atom_distance_A': float(distances.min()),
        'n_atom_pairs_within_4A': int(sum(len(x) for x in close_pairs)),
        'n_atoms_A_within_4A': int(sum(len(x) > 0 for x in close_pairs)),
    }


def main():
    uniprot = json.load(open(DATA / 'uniprot_P24394.json'))
    uniprot_seq = uniprot['sequence']['value']
    models = {p: load_structure(p) for p in ['6WGL', '3BPN', '3BPO', '1IAR']}
    ab_heavy = chain_by_entity(models['6WGL'], '6WGL', 1)
    ab_light = chain_by_entity(models['6WGL'], '6WGL', 2)
    rec_ab = chain_by_entity(models['6WGL'], '6WGL', 3)
    rec_il4 = chain_by_entity(models['3BPN'], '3BPN', 2)
    il4 = chain_by_entity(models['3BPN'], '3BPN', 1)
    rec_il13 = chain_by_entity(models['3BPO'], '3BPO', 2)
    il13 = chain_by_entity(models['3BPO'], '3BPO', 1)
    rec_iar = chain_by_entity(models['1IAR'], '1IAR', 2)
    il4_iar = chain_by_entity(models['1IAR'], '1IAR', 1)

    rec_ab_res = protein_residues(rec_ab)
    rec_ab_map, rec_ab_alignment = map_to_uniprot(rec_ab_res, uniprot_seq)
    results = {
        'inputs': {
            'uniprot': UNIPROT_ID,
            'uniprot_length': len(uniprot_seq),
            'extracellular_domain_UniProt': [26, 232],
            'pdb_6WGL_resolution_A': 2.82,
            'pdb_6WGL_receptor_observed_UniProt_range': [min(rec_ab_map.values()), max(rec_ab_map.values())],
            'pdb_6WGL_receptor_n_observed_residues': len(rec_ab_res),
            'pdb_6WGL_receptor_sequence_identity_to_UniProt': rec_ab_alignment.counts().identities / len(rec_ab_res),
            'pdb_6WGL_receptor_auth_numbering': [rec_ab_res[0].id[1], rec_ab_res[-1].id[1]],
            'pdb_6WGL_is_intact_antibody': False,
            'pdb_6WGL_is_antibody_Fab': True,
        }
    }

    results['dupilumab_Fab_receptor'] = interface_stats(rec_ab, ab_heavy)
    results['dupilumab_Fab_receptor']['bsa'] = interface_bsa(rec_ab, [ab_heavy, ab_light])
    results['dupilumab_Fab_receptor']['light_chain'] = interface_stats(rec_ab, ab_light)
    results['dupilumab_Fab_receptor']['random_orientation_control'] = random_orientation_control(
        rec_ab, [ab_heavy, ab_light], n=1000)

    results['IL4_receptor'] = interface_stats(rec_il4, il4)
    results['IL4_receptor']['bsa'] = interface_bsa(rec_il4, [il4])
    results['IL13_receptor'] = interface_stats(rec_il13, il13)
    results['IL13_receptor']['bsa'] = interface_bsa(rec_il13, [il13])
    results['IL4_receptor_1IAR_replicate'] = interface_stats(rec_iar, il4_iar)
    results['IL4_receptor_1IAR_replicate']['bsa'] = interface_bsa(rec_iar, [il4_iar])

    maps = {}
    for name, chain in [('6WGL', rec_ab), ('3BPN', rec_il4), ('3BPO', rec_il13), ('1IAR', rec_iar)]:
        mp, al = map_to_uniprot(protein_residues(chain), uniprot_seq)
        maps[name] = mp
    ab_contacts_u = {maps['6WGL'][r] for r in results['dupilumab_Fab_receptor']['residues_A_contact']}
    il4_contacts_u = {maps['3BPN'][r] for r in results['IL4_receptor']['residues_A_contact']}
    il13_contacts_u = {maps['3BPO'][r] for r in results['IL13_receptor']['residues_A_contact']}
    il4_iar_contacts_u = {maps['1IAR'][r] for r in results['IL4_receptor_1IAR_replicate']['residues_A_contact']}
    results['UniProt_contact_sets'] = {
        'dupilumab_Fab': sorted(ab_contacts_u),
        'IL4': sorted(il4_contacts_u),
        'IL13': sorted(il13_contacts_u),
        'IL4_1IAR_replicate': sorted(il4_iar_contacts_u),
        'IL4_IL13_shared': sorted(il4_contacts_u & il13_contacts_u),
        'dupilumab_IL4_overlap': sorted(ab_contacts_u & il4_contacts_u),
        'dupilumab_IL13_overlap': sorted(ab_contacts_u & il13_contacts_u),
        'dupilumab_IL4_IL13_triple_overlap': sorted(ab_contacts_u & il4_contacts_u & il13_contacts_u),
        'IL4_IL13_jaccard': len(il4_contacts_u & il13_contacts_u) / len(il4_contacts_u | il13_contacts_u),
        'dupilumab_IL4_jaccard': len(ab_contacts_u & il4_contacts_u) / len(ab_contacts_u | il4_contacts_u),
        'dupilumab_IL13_jaccard': len(ab_contacts_u & il13_contacts_u) / len(ab_contacts_u | il13_contacts_u),
        'IL4_replicate_jaccard': len(il4_contacts_u & il4_iar_contacts_u) / len(il4_contacts_u | il4_iar_contacts_u),
    }

    alignments = {}
    for pdb_id, moving_rec, moving_ligand in [
        ('3BPN', rec_il4, il4), ('3BPO', rec_il13, il13), ('1IAR', rec_iar, il4_iar)
    ]:
        moving_map = maps[pdb_id]
        moving_by_uniprot = {moving_map[r.id]: r for r in protein_residues(moving_rec)}
        shared = [(rec_ab_map[r.id], r, moving_by_uniprot[rec_ab_map[r.id]]) for r in rec_ab_res
                  if r.id in rec_ab_map and rec_ab_map[r.id] in moving_by_uniprot]
        fixed_atoms = [r['CA'] for _, r, _ in shared]
        moving_atoms = [mr['CA'] for _, _, mr in shared]
        sup = Superimposer()
        sup.set_atoms(fixed_atoms, moving_atoms)
        rot, tran = sup.rotran
        before = coord_atoms(atoms_of(protein_residues(moving_ligand))).copy()
        transform_chain(moving_ligand, rot, tran)
        after = coord_atoms(atoms_of(protein_residues(moving_ligand)))
        rmsd = float(np.sqrt(np.mean(np.sum((fixed_atoms[0].coord * 0 + 0) ** 2)))) if False else float(sup.rms)
        distance = min_interchain_distance([ab_heavy, ab_light], [moving_ligand])
        distance.update({
            'receptor_alignment_n_CA': len(shared),
            'receptor_alignment_rmsd_A': rmsd,
            'ligand_coordinate_displacement_rmsd_A': float(np.sqrt(np.mean(np.sum((after - before) ** 2, axis=1)))),
        })
        alignments[pdb_id] = distance

    results['receptor_aligned_steric_competition'] = alignments
    results['interpretation_limits'] = [
        'The crystal structure measures a dupilumab Fab, not an intact IgG.',
        'The structure does not measure binding affinity, kinetics, occupancy in patients, or efficacy.',
        'Steric competition is assessed by receptor-superimposed experimental ligand and antibody coordinates, not docking.',
        'Receptor residue contacts are defined by a 4.5 A heavy-atom cutoff.',
    ]

    def serializable(obj):
        if isinstance(obj, (np.integer,)): return int(obj)
        if isinstance(obj, (np.floating,)): return float(obj)
        if isinstance(obj, np.ndarray): return obj.tolist()
        raise TypeError(type(obj))

    with open(OUT / 'structure_results.json', 'w') as f:
        json.dump(results, f, indent=2, default=serializable)

    with open(OUT / 'structure_contact_residues.tsv', 'w') as f:
        f.write('interface\tchain\tpdb_residue_id\tuniprot_position\tresidue\n')
        interface_defs = [
            ('dupilumab_Fab', '6WGL', results['dupilumab_Fab_receptor']['residues_A_contact'], rec_ab),
            ('IL4', '3BPN', results['IL4_receptor']['residues_A_contact'], rec_il4),
            ('IL13', '3BPO', results['IL13_receptor']['residues_A_contact'], rec_il13),
            ('IL4_1IAR', '1IAR', results['IL4_receptor_1IAR_replicate']['residues_A_contact'], rec_iar),
        ]
        for interface, pdb_id, contact_ids, chain in interface_defs:
            for rid in contact_ids:
                residue = chain[rid]
                f.write(f'{interface}\t{pdb_id}_receptor\t{rid[1]}\t{maps[pdb_id][rid]}\t{residue.resname}\n')

    print(json.dumps({
        '6WGL_receptor_UniProt_range': results['inputs']['pdb_6WGL_receptor_observed_UniProt_range'],
        '6WGL_receptor_identity': results['inputs']['pdb_6WGL_receptor_sequence_identity_to_UniProt'],
        'dupilumab_contacts': results['dupilumab_Fab_receptor']['atom_pairs_within_cutoff'],
        'dupilumab_receptor_residues': results['dupilumab_Fab_receptor']['n_residues_A_contact'],
        'dupilumab_antibody_residues': results['dupilumab_Fab_receptor']['n_residues_B_contact'],
        'dupilumab_bsa_A2': results['dupilumab_Fab_receptor']['bsa']['buried_surface_area_A2'],
        'dupilumab_min_distance_A': results['dupilumab_Fab_receptor']['min_heavy_atom_distance_A'],
        'random_allowed_n': results['dupilumab_Fab_receptor']['random_orientation_control']['n_sterically_allowed_min_distance_ge_2_4A'],
        'random_allowed_contacts_95pct': results['dupilumab_Fab_receptor']['random_orientation_control']['allowed_random_contact_count_95th_percentile'],
        'random_allowed_contacts_max': results['dupilumab_Fab_receptor']['random_orientation_control']['allowed_random_contact_count_max'],
        'IL4_contacts': results['IL4_receptor']['atom_pairs_within_cutoff'],
        'IL4_bsa_A2': results['IL4_receptor']['bsa']['buried_surface_area_A2'],
        'IL13_contacts': results['IL13_receptor']['atom_pairs_within_cutoff'],
        'IL13_bsa_A2': results['IL13_receptor']['bsa']['buried_surface_area_A2'],
        'IL4_1IAR_contacts': results['IL4_receptor_1IAR_replicate']['atom_pairs_within_cutoff'],
        'contact_sets': results['UniProt_contact_sets'],
        'steric_competition': results['receptor_aligned_steric_competition'],
    }, indent=2, default=serializable))


if __name__ == '__main__':
    main()
