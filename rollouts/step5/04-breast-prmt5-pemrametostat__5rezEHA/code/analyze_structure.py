import json
import math
from pathlib import Path

import gemmi
import numpy as np
import pandas as pd
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SVDSuperimposer import SVDSuperimposer


ROOT = Path('/app')
STRUCT = ROOT / 'data' / 'structures'
OUT = ROOT / 'analysis' / 'structure_outputs'
OUT.mkdir(parents=True, exist_ok=True)


def atom_records(path):
    data = MMCIF2Dict(str(path))
    columns = {
        'element': '_atom_site.type_symbol',
        'atom': '_atom_site.label_atom_id',
        'residue': '_atom_site.label_comp_id',
        'auth_residue': '_atom_site.auth_comp_id',
        'chain': '_atom_site.label_asym_id',
        'auth_chain': '_atom_site.auth_asym_id',
        'seq': '_atom_site.label_seq_id',
        'auth_seq': '_atom_site.auth_seq_id',
        'x': '_atom_site.Cartn_x',
        'y': '_atom_site.Cartn_y',
        'z': '_atom_site.Cartn_z',
        'occupancy': '_atom_site.occupancy',
        'bfactor': '_atom_site.B_iso_or_equiv',
        'model': '_atom_site.pdbx_PDB_model_num',
    }
    rows = []
    for index in range(len(data['_atom_site.id'])):
        row = {name: data[tag][index] for name, tag in columns.items()}
        if row['model'] != '1':
            continue
        for name in ['x', 'y', 'z', 'occupancy', 'bfactor']:
            row[name] = float(row[name])
        row['coord'] = np.array([row['x'], row['y'], row['z']])
        rows.append(row)
    return rows


def distance(first, second):
    return float(np.linalg.norm(first - second))


def periodic_delta(delta, cell):
    lengths = np.array([cell.a, cell.b, cell.c])
    return delta - np.round(delta / lengths) * lengths


def atom_label(atom):
    return f"{atom['auth_chain']}:{atom['auth_residue']}{atom['auth_seq']}:{atom['atom']}"


def density_map(sf_path, amplitude_tag, phase_tag):
    block = gemmi.cif.read_file(str(sf_path)).sole_block()
    reflections = block.get_mmcif_category('_refln.')
    indices = []
    values = []
    for index in range(len(reflections['index_h'])):
        try:
            amplitude = float(reflections[amplitude_tag][index])
            phase = float(reflections[phase_tag][index])
        except (ValueError, TypeError):
            continue
        if not np.isfinite(amplitude) or not np.isfinite(phase):
            continue
        indices.append([
            int(reflections['index_h'][index]),
            int(reflections['index_k'][index]),
            int(reflections['index_l'][index]),
        ])
        radians = math.radians(phase)
        values.append(amplitude * complex(math.cos(radians), math.sin(radians)))
    structure = gemmi.read_structure(str(STRUCT / '9MGL.cif'))
    spacegroup = gemmi.find_spacegroup_by_name(structure.spacegroup_hm)
    data = gemmi.ComplexAsuData(
        structure.cell,
        spacegroup,
        np.asarray(indices, dtype=np.int32),
        np.asarray(values, dtype=np.complex64),
    )
    data.ensure_asu()
    density = data.transform_f_phi_to_map(sample_rate=4.0)
    return density, len(indices)


def local_shell_statistics(density, coord, inner=3.0, outer=6.0):
    fractional = density.unit_cell.fractionalize(gemmi.Position(*coord))
    spacing = np.array(density.spacing)
    window = int(math.ceil(outer / min(spacing))) + 1
    shape = np.array(density.shape)
    center = np.array([
        int(round(fractional.x * shape[0])),
        int(round(fractional.y * shape[1])),
        int(round(fractional.z * shape[2])),
    ])
    values = []
    for dx in range(-window, window + 1):
        for dy in range(-window, window + 1):
            for dz in range(-window, window + 1):
                indices = (center + np.array([dx, dy, dz])) % shape
                position = density.get_position(*indices)
                delta = periodic_delta(np.array([position.x, position.y, position.z]) - coord, density.unit_cell)
                separation = np.linalg.norm(delta)
                if inner <= separation <= outer:
                    values.append(density.get_value(*indices))
    if len(values) < 10 or np.std(values) == 0:
        return float('nan'), float('nan'), len(values)
    return float(np.mean(values)), float(np.std(values)), len(values)


def grid_box_correlation(first, second, ligand_coords, radius=3.0):
    points_first = []
    points_second = []
    lower = ligand_coords.min(axis=0) - radius
    upper = ligand_coords.max(axis=0) + radius
    shape = np.array(first.shape)
    lower_fractional = first.unit_cell.fractionalize(gemmi.Position(*lower))
    upper_fractional = first.unit_cell.fractionalize(gemmi.Position(*upper))
    lower_components = [lower_fractional.x % 1.0, lower_fractional.y % 1.0, lower_fractional.z % 1.0]
    upper_components = [upper_fractional.x % 1.0, upper_fractional.y % 1.0, upper_fractional.z % 1.0]
    axis_indices = []
    for axis in range(3):
        low = int(math.floor(lower_components[axis] * shape[axis]))
        high = int(math.ceil(upper_components[axis] * shape[axis]))
        if low <= high:
            axis_indices.append(list(range(low, high + 1)))
        else:
            axis_indices.append(list(range(low, shape[axis])) + list(range(0, high + 1)))
    for ix in axis_indices[0]:
        for iy in axis_indices[1]:
            for iz in axis_indices[2]:
                position = first.get_position(ix, iy, iz)
                coord = np.array([position.x, position.y, position.z])
                if np.min(np.linalg.norm(periodic_delta(ligand_coords - coord, first.unit_cell), axis=1)) <= radius:
                    points_first.append(first.get_value(ix, iy, iz))
                    points_second.append(second.get_value(ix, iy, iz))
    return float(np.corrcoef(points_first, points_second)[0, 1]), len(points_first)


def main():
    atoms = atom_records(STRUCT / '9MGL.cif')
    ligand = [atom for atom in atoms if atom['residue'] == 'A1BLM']
    protein = [atom for atom in atoms if atom['residue'] not in {'A1BLM', 'MTA', 'SO4', 'EDO', 'PEG', 'HOH'}]
    protein_heavy = [atom for atom in protein if atom['element'] not in {'H', 'D'}]
    ligand_heavy = [atom for atom in ligand if atom['element'] not in {'H', 'D'}]
    ligand_coords = np.array([atom['coord'] for atom in ligand_heavy])

    nearest_rows = []
    for atom in ligand_heavy:
        contacts = sorted(
            [(distance(atom['coord'], other['coord']), other) for other in protein_heavy],
            key=lambda item: item[0],
        )
        nearest_rows.append({
            'ligand_atom': atom['atom'],
            'element': atom['element'],
            'occupancy': atom['occupancy'],
            'bfactor': atom['bfactor'],
            'nearest_residue': f"{contacts[0][1]['auth_chain']}:{contacts[0][1]['auth_residue']}{contacts[0][1]['auth_seq']}",
            'nearest_atom': contacts[0][1]['atom'],
            'nearest_distance_A': contacts[0][0],
            'protein_heavy_contacts_within_3.5A': sum(d <= 3.5 for d, _ in contacts),
            'protein_heavy_contacts_within_4.0A': sum(d <= 4.0 for d, _ in contacts),
        })
    pd.DataFrame(nearest_rows).to_csv(OUT / 'ligand_contacts.csv', index=False)

    hbond_rows = []
    acceptors = [atom for atom in protein_heavy + ligand_heavy if atom['element'] in {'N', 'O', 'S'}]
    for hydrogen in [atom for atom in atoms if atom['element'] == 'H']:
        donors = [atom for atom in protein_heavy + ligand_heavy if atom['element'] in {'N', 'O', 'S'} and distance(atom['coord'], hydrogen['coord']) < 1.25]
        for donor in donors:
            for acceptor in acceptors:
                if acceptor is donor or donor['chain'] == acceptor['chain'] and donor['auth_seq'] == acceptor['auth_seq'] and donor['residue'] == acceptor['residue']:
                    continue
                hydrogen_distance = distance(hydrogen['coord'], acceptor['coord'])
                if hydrogen_distance > 2.6:
                    continue
                heavy_distance = distance(donor['coord'], acceptor['coord'])
                if heavy_distance > 3.6:
                    continue
                first_vector = donor['coord'] - hydrogen['coord']
                second_vector = acceptor['coord'] - hydrogen['coord']
                cosine = np.dot(first_vector, second_vector) / (np.linalg.norm(first_vector) * np.linalg.norm(second_vector))
                angle = math.degrees(math.acos(float(np.clip(cosine, -1, 1))))
                if angle >= 120:
                    hbond_rows.append({
                        'donor': atom_label(donor),
                        'hydrogen': atom_label(hydrogen),
                        'acceptor': atom_label(acceptor),
                        'donor_H_A': heavy_distance,
                        'H_acceptor_A': hydrogen_distance,
                        'angle_degrees': angle,
                    })
    hbonds = pd.DataFrame(hbond_rows).drop_duplicates().sort_values('H_acceptor_A')
    hbonds.to_csv(OUT / 'hbonds.csv', index=False)

    reference_atoms = atom_records(STRUCT / '4GQB.cif')
    target_ca = {atom['auth_seq']: atom['coord'] for atom in atoms if atom['chain'] == 'A' and atom['residue'] != 'A1BLM' and atom['atom'] == 'CA'}
    reference_ca = {atom['auth_seq']: atom['coord'] for atom in reference_atoms if atom['chain'] == 'A' and atom['residue'] != '0XU' and atom['atom'] == 'CA'}
    common = sorted(set(target_ca) & set(reference_ca))
    superimposer = SVDSuperimposer()
    superimposer.set(np.array([target_ca[key] for key in common]), np.array([reference_ca[key] for key in common]))
    superimposer.run()
    rotation, translation = superimposer.get_rotran()
    sam_atoms = [atom for atom in reference_atoms if atom['residue'] == '0XU' and atom['element'] not in {'H', 'D'}]
    sam_coords = np.array([np.dot(atom['coord'], rotation) + translation for atom in sam_atoms])
    overlap = np.min(np.linalg.norm(ligand_coords[:, None, :] - sam_coords[None, :, :], axis=2), axis=1)
    mta_atoms = [atom for atom in atoms if atom['residue'] == 'MTA' and atom['element'] not in {'H', 'D'}]
    mta_coords = np.array([atom['coord'] for atom in mta_atoms])
    mta_overlap = np.min(np.linalg.norm(mta_coords[:, None, :] - sam_coords[None, :, :], axis=2), axis=1)
    substrate_atoms = [atom for atom in reference_atoms if atom['chain'] == 'C' and atom['element'] not in {'H', 'D'}]
    substrate_coords = np.array([np.dot(atom['coord'], rotation) + translation for atom in substrate_atoms])
    substrate_overlap = np.min(np.linalg.norm(ligand_coords[:, None, :] - substrate_coords[None, :, :], axis=2), axis=1)
    nearest_substrate_index = int(np.unravel_index(np.argmin(np.linalg.norm(ligand_coords[:, None, :] - substrate_coords[None, :, :], axis=2)), (len(ligand_coords), len(substrate_coords)))[1])
    nearest_substrate_atom = substrate_atoms[nearest_substrate_index]
    glu444_atoms = [atom for atom in protein_heavy if atom['auth_residue'] == 'GLU' and atom['auth_seq'] == '444']
    glu444_distance = min(distance(ligand_atom['coord'], glu_atom['coord']) for ligand_atom in ligand_heavy for glu_atom in glu444_atoms)
    overlap_rows = []
    for atom, sam_distance, substrate_distance in zip(ligand_heavy, overlap, substrate_overlap):
        overlap_rows.append({
            'ligand_atom': atom['atom'],
            'nearest_SAM_analog_0XU_atom_A': sam_distance,
            'nearest_histone_H4_substrate_atom_A': substrate_distance,
        })
    pd.DataFrame(overlap_rows).to_csv(OUT / 'reference_overlap.csv', index=False)

    two_fofc, reflection_count = density_map(STRUCT / '9MGL-sf.cif', 'pdbx_FWT', 'pdbx_PHWT')
    difference, _ = density_map(STRUCT / '9MGL-sf.cif', 'pdbx_DELFWT', 'pdbx_DELPHWT')
    density_rows = []
    for atom in ligand_heavy:
        coord = atom['coord']
        two_fofc_value = two_fofc.interpolate_value(gemmi.Position(*coord))
        difference_value = difference.interpolate_value(gemmi.Position(*coord))
        shell_mean, shell_sd, shell_count = local_shell_statistics(two_fofc, coord)
        density_rows.append({
            'ligand_atom': atom['atom'],
            'element': atom['element'],
            'two_fofc_density': two_fofc_value,
            'two_fofc_local_sigma': (two_fofc_value - shell_mean) / shell_sd,
            'difference_density': difference_value,
            'local_shell_points': shell_count,
        })
    density_frame = pd.DataFrame(density_rows)
    density_frame.to_csv(OUT / 'ligand_density.csv', index=False)

    calculator = gemmi.DensityCalculatorX()
    structure = gemmi.read_structure(str(STRUCT / '9MGL.cif'))
    calculator.set_grid_cell_and_spacegroup(structure)
    calculator.d_min = 2.25
    calculator.initialize_grid()
    calculator.grid.set_size(*two_fofc.shape)
    calculator.add_model_density_to_grid(structure[0])
    rscc_two_fofc, box_points = grid_box_correlation(two_fofc, calculator.grid, ligand_coords)
    rscc_difference, _ = grid_box_correlation(difference, calculator.grid, ligand_coords)

    entry_data = MMCIF2Dict(str(STRUCT / '9MGL.cif'))
    ligand_data = MMCIF2Dict(str(STRUCT / 'A1BLM.cif'))
    contact_counts = {
        'pdb_entry': '9MGL',
        'protein_uniprot': 'O14744',
        'ligand_comp_id': 'A1BLM',
        'ligand_name': ligand_data['_chem_comp.name'][0],
        'ligand_formula': ligand_data['_chem_comp.formula'][0],
        'resolution_A': float(entry_data['_refine.ls_d_res_high'][0]),
        'Rwork': float(entry_data['_refine.ls_R_factor_R_work'][0]),
        'Rfree': float(entry_data['_refine.ls_R_factor_R_free'][0]),
        'ligand_heavy_atoms': len(ligand_heavy),
        'mean_occupancy': float(np.mean([atom['occupancy'] for atom in ligand_heavy])),
        'median_bfactor': float(np.median([atom['bfactor'] for atom in ligand_heavy])),
        'minimum_2fofc_local_sigma': float(density_frame['two_fofc_local_sigma'].min()),
        'median_2fofc_local_sigma': float(density_frame['two_fofc_local_sigma'].median()),
        'mean_difference_density': float(density_frame['difference_density'].mean()),
        'mean_2fofc_local_sigma': float(density_frame['two_fofc_local_sigma'].mean()),
        'fraction_2fofc_atoms_positive': float((density_frame['two_fofc_local_sigma'] > 0).mean()),
        'fraction_2fofc_atoms_above_1sigma': float((density_frame['two_fofc_local_sigma'] >= 1).mean()),
        'fraction_ligand_atoms_within_4A_of_SAM_analog': float(np.mean(overlap <= 4.0)),
        'fraction_MTA_atoms_within_4A_of_SAM_analog': float(np.mean(mta_overlap <= 4.0)),
        'minimum_pemrametostat_to_GLU444_OE_A': glu444_distance,
        'nearest_H4_substrate_residue': f"{nearest_substrate_atom['auth_chain']}:{nearest_substrate_atom['auth_residue']}{nearest_substrate_atom['auth_seq']}",
        'minimum_pemrametostat_to_H4_substrate_A': float(np.min(np.linalg.norm(ligand_coords[:, None, :] - substrate_coords[None, :, :], axis=2))),
        'fraction_ligand_atoms_within_4A_of_H4_substrate': float(np.mean(substrate_overlap <= 4.0)),
        'reference_Calpha_RMSD_A': float(superimposer.get_rms()),
        'reference_Calpha_atoms': len(common),
        '2fofc_ligand_box_RSCC': rscc_two_fofc,
        'difference_ligand_box_RSCC': rscc_difference,
        'ligand_box_grid_points': box_points,
        'structure_factor_coefficients_used': reflection_count,
    }
    (OUT / 'summary.json').write_text(json.dumps(contact_counts, indent=2) + '\n')
    print(json.dumps(contact_counts, indent=2))
    print('\nClosest protein contacts:')
    print(pd.DataFrame(nearest_rows).sort_values('nearest_distance_A').head(15).to_string(index=False))
    ligand_hbonds = hbonds[hbonds['donor'].str.contains('A1BLM') | hbonds['acceptor'].str.contains('A1BLM')]
    print('\nLigand polar contacts:')
    print(ligand_hbonds.to_string(index=False))


if __name__ == '__main__':
    main()
