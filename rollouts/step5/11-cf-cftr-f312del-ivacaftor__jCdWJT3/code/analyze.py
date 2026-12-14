import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from openpyxl import load_workbook
from scipy import stats
from scipy.optimize import curve_fit
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.oneway import anova_oneway


ROOT = Path('/app')
DATA = ROOT / 'data'
ANALYSIS = ROOT / 'analysis'
WORKBOOK = DATA / 'jci.insight.148841.sdd1.xlsx'
PDB = DATA / '6O2P.pdb'
CIF = DATA / '6O2P.cif'
UNIPROT = DATA / 'P13569.json'


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def numeric_values(workbook, sheet, row, first_column, last_column):
    worksheet = workbook[sheet]
    values = []
    coordinates = []
    for column in range(first_column, last_column + 1):
        value = worksheet.cell(row, column).value
        if isinstance(value, (int, float)) and not isinstance(value, bool):
            values.append(float(value))
            coordinates.append(worksheet.cell(row, column).coordinate)
    return np.asarray(values, dtype=float), coordinates


def summarize(values):
    values = np.asarray(values, dtype=float)
    count = len(values)
    mean = float(np.mean(values))
    sd = float(np.std(values, ddof=1))
    sem = sd / math.sqrt(count)
    half_width = float(stats.t.ppf(0.975, count - 1) * sem)
    return {
        'n': count,
        'mean': mean,
        'sd': sd,
        'sem': sem,
        'ci95': [mean - half_width, mean + half_width],
        'values': values.tolist(),
    }


def compare(test_values, reference_values):
    test_values = np.asarray(test_values, dtype=float)
    reference_values = np.asarray(reference_values, dtype=float)
    difference = float(np.mean(test_values) - np.mean(reference_values))
    test_variance_term = np.var(test_values, ddof=1) / len(test_values)
    reference_variance_term = np.var(reference_values, ddof=1) / len(reference_values)
    standard_error = math.sqrt(test_variance_term + reference_variance_term)
    degrees_freedom = (
        (test_variance_term + reference_variance_term) ** 2
        / (
            test_variance_term ** 2 / (len(test_values) - 1)
            + reference_variance_term ** 2 / (len(reference_values) - 1)
        )
    )
    statistic = difference / standard_error
    p_value = float(2 * stats.t.sf(abs(statistic), degrees_freedom))
    half_width = float(stats.t.ppf(0.975, degrees_freedom) * standard_error)
    pooled_sd = math.sqrt(
        (
            (len(test_values) - 1) * np.var(test_values, ddof=1)
            + (len(reference_values) - 1) * np.var(reference_values, ddof=1)
        )
        / (len(test_values) + len(reference_values) - 2)
    )
    correction = 1 - 3 / (4 * (len(test_values) + len(reference_values)) - 9)
    student_p_value = float(stats.ttest_ind(test_values, reference_values, equal_var=True).pvalue)
    return {
        'difference': difference,
        'ci95': [difference - half_width, difference + half_width],
        'welch_df': float(degrees_freedom),
        'welch_t': float(statistic),
        'welch_p': p_value,
        'student_p_sensitivity': student_p_value,
        'hedges_g': float(correction * difference / pooled_sd),
    }


def write_csv(path, rows):
    if not rows:
        return
    fieldnames = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({
                key: json.dumps(value) if isinstance(value, (list, dict)) else value
                for key, value in row.items()
            })


def four_parameter_logistic(dose, bottom, hill, top, ec50):
    return bottom + (top - bottom) / (1 + (ec50 / dose) ** hill)


def main():
    workbook = load_workbook(WORKBOOK, data_only=False)
    results = {
        'sources': {
            str(path): {'sha256': sha256(path), 'bytes': path.stat().st_size}
            for path in [WORKBOOK, PDB, CIF, UNIPROT]
        },
        'methods': {
            'workbook_inputs': 'Numeric raw cells only; formulas, cached results, and annotation p-values were not used as evidence.',
            'comparisons': 'Two-sided Welch tests and Welch confidence intervals; Hedges g effect sizes. Student p-values are sensitivity analyses only.',
            'multiplicity': 'Benjamini-Hochberg across the four Figure 4 endpoints.',
            'current_sign': 'Figure 4 and Figure 5 current amplitude is reported as the absolute value of the negative recorded currents.',
            'dose_response': 'Unweighted four-parameter logistic fits to the six Figure 7 means; covariance intervals are descriptive because raw replicates are absent.',
        },
    }

    figure2_sheet = 'Source Data for Figure 2'
    figure2_groups = {}
    for name, first_column, last_column in [
        ('F312del/F508del', 2, 2),
        ('F508del/WT', 4, 4),
        ('WT/WT', 6, 6),
    ]:
        values = np.asarray([
            workbook[figure2_sheet].cell(row, first_column).value
            for row in range(7, 19)
            if isinstance(workbook[figure2_sheet].cell(row, first_column).value, (int, float))
        ], dtype=float)
        figure2_groups[name] = summarize(values)
    for name in ['F312del/F508del', 'F508del/WT']:
        figure2_groups[name]['ratio_to_WT'] = float(np.mean(figure2_groups[name]['values']) / figure2_groups['WT/WT']['mean'])
    figure2_groups['comparisons'] = {
        'F312del/F508del_minus_WT/WT': compare(figure2_groups['F312del/F508del']['values'], figure2_groups['WT/WT']['values']),
        'F312del/F508del_minus_F508del/WT': compare(figure2_groups['F312del/F508del']['values'], figure2_groups['F508del/WT']['values']),
        'F508del/WT_minus_WT/WT': compare(figure2_groups['F508del/WT']['values'], figure2_groups['WT/WT']['values']),
    }
    welch_anova = anova_oneway(
        [figure2_groups[name]['values'] for name in ['F312del/F508del', 'F508del/WT', 'WT/WT']],
        use_var='unequal',
    )
    figure2_groups['welch_anova'] = {
        'statistic': float(welch_anova.statistic),
        'p': float(welch_anova.pvalue),
        'df': [float(welch_anova.df_num), float(welch_anova.df_denom)],
    }
    results['figure2_organoid_current'] = figure2_groups

    figure4_sheet = 'Source Data for Figure 4'
    figure4_endpoints = {}
    for name, mutant_row, wild_type_row in [
        ('current_amplitude_abs', 7, 6),
        ('open_probability', 16, 15),
        ('mean_burst_duration', 25, 24),
        ('interburst_interval', 34, 33),
    ]:
        mutant_values, mutant_cells = numeric_values(workbook, figure4_sheet, mutant_row, 2, 9)
        wild_type_values, wild_type_cells = numeric_values(workbook, figure4_sheet, wild_type_row, 2, 9)
        if name == 'current_amplitude_abs':
            mutant_values = np.abs(mutant_values)
            wild_type_values = np.abs(wild_type_values)
        figure4_endpoints[name] = {
            'F312del': summarize(mutant_values),
            'WT': summarize(wild_type_values),
            'F312del_cells': mutant_cells,
            'WT_cells': wild_type_cells,
            'comparison': compare(mutant_values, wild_type_values),
            'relative_change': float(np.mean(mutant_values) / np.mean(wild_type_values) - 1),
        }
    p_values = [figure4_endpoints[name]['comparison']['welch_p'] for name in figure4_endpoints]
    adjusted = multipletests(p_values, alpha=0.05, method='fdr_bh')[1]
    for name, q_value in zip(figure4_endpoints, adjusted):
        figure4_endpoints[name]['comparison']['bh_q_across_figure4'] = float(q_value)
    results['figure4_single_channel'] = figure4_endpoints

    figure5_sheet = 'Source Data for Figure 5'
    figure5 = {}
    for endpoint, rows in [('current_amplitude_abs', range(6, 11)), ('open_probability', range(18, 23))]:
        dose_rows = []
        all_values = []
        for row in rows:
            values, cells = numeric_values(workbook, figure5_sheet, row, 2, 9)
            if endpoint == 'current_amplitude_abs':
                values = np.abs(values)
            dose_rows.append({
                'label': workbook[figure5_sheet].cell(row, 1).value,
                'row': row,
                'cells': cells,
                'summary': summarize(values),
            })
            all_values.append(values)
        anova = anova_oneway(all_values, use_var='unequal')
        control_values = all_values[0]
        for dose_row, values in zip(dose_rows[1:], all_values[1:]):
            dose_row['comparison_to_control'] = compare(values, control_values)
            dose_row['ratio_to_control'] = float(np.mean(values) / np.mean(control_values))
        figure5[endpoint] = {
            'doses': dose_rows,
            'welch_anova': {
                'statistic': float(anova.statistic),
                'p': float(anova.pvalue),
                'df': [float(anova.df_num), float(anova.df_denom)],
            },
        }
    results['figure5_VX770_perturbation'] = figure5

    figure6a_sheet = 'Source Data for Figure 6A'
    figure6a = {}
    for group_name, rows in [
        ('transient_HEK293', {'F312del': 6, 'F508del': 7, 'WT': 8}),
        ('stable_CFBE', {'WT': 21, 'F312del_C1': 22, 'F312del_C2': 23}),
    ]:
        groups = {}
        for name, row in rows.items():
            values, cells = numeric_values(workbook, figure6a_sheet, row, 2, 4)
            groups[name] = {'summary': summarize(values), 'cells': cells}
        if group_name == 'transient_HEK293':
            groups['F312del_minus_WT'] = compare(groups['F312del']['summary']['values'], groups['WT']['summary']['values'])
            groups['F508del_minus_WT'] = compare(groups['F508del']['summary']['values'], groups['WT']['summary']['values'])
        else:
            groups['F312del_C1_minus_WT'] = compare(groups['F312del_C1']['summary']['values'], groups['WT']['summary']['values'])
            groups['F312del_C2_minus_WT'] = compare(groups['F312del_C2']['summary']['values'], groups['WT']['summary']['values'])
            stable_p_values = [groups['F312del_C1_minus_WT']['welch_p'], groups['F312del_C2_minus_WT']['welch_p']]
            stable_q_values = multipletests(stable_p_values, alpha=0.05, method='fdr_bh')[1]
            groups['F312del_C1_minus_WT']['bh_q_across_two_clones'] = float(stable_q_values[0])
            groups['F312del_C2_minus_WT']['bh_q_across_two_clones'] = float(stable_q_values[1])
        figure6a[group_name] = groups
    results['figure6a_bandC_ratio'] = figure6a

    figure6b_sheet = 'Source Data for Figure 6B'
    figure6b_function = {}
    for name, rows in [
        ('F312del_C1', range(57, 69)),
        ('F312del_C2', range(70, 74)),
        ('F508del_C1', range(75, 78)),
        ('F508del_C2', range(79, 83)),
        ('WT_clone1', range(84, 88)),
    ]:
        values = np.asarray([workbook[figure6b_sheet].cell(row, 3).value for row in rows], dtype=float)
        figure6b_function[name] = summarize(values)
    for name in ['F312del_C1', 'F312del_C2', 'F508del_C1', 'F508del_C2']:
        figure6b_function[name]['ratio_to_WT_clone1'] = float(figure6b_function[name]['mean'] / figure6b_function['WT_clone1']['mean'])
    results['figure6b_delta_Isc'] = figure6b_function

    qpcr = {}
    for assay_name, first_row in [('CFTR2', 4), ('CFTR5', 7), ('HPRT1', 10)]:
        sample_mean_ct = []
        for column in range(2, 6):
            values = [workbook[figure6b_sheet].cell(row, column).value for row in range(first_row, first_row + 3)]
            sample_mean_ct.append(float(np.mean(values)))
        qpcr[assay_name] = {'sample_mean_Ct': sample_mean_ct, 'technical_replicates_per_sample': 3}
    for assay_name in ['CFTR2', 'CFTR5']:
        delta_ct = np.asarray(qpcr[assay_name]['sample_mean_Ct']) - np.asarray(qpcr['HPRT1']['sample_mean_Ct'])
        relative_values = np.exp2(-delta_ct)
        qpcr[assay_name]['delta_Ct'] = delta_ct.tolist()
        qpcr[assay_name]['relative_to_HPRT1'] = summarize(relative_values)
    results['figure6b_qpcr_F312del_C2'] = qpcr

    figure7_sheet = 'Source Data for Figure 7'
    doses = np.asarray([workbook[figure7_sheet].cell(row, 1).value for row in range(6, 12)], dtype=float)
    figure7_fits = {}
    figure7_dose_rows = []
    for name, mean_column in [
        ('F312del_C1', 2),
        ('F312del_C2', 5),
        ('G551D_C4', 8),
        ('G551D_C5', 11),
        ('WT', 14),
        ('F508C', 17),
    ]:
        means = np.asarray([workbook[figure7_sheet].cell(row, mean_column).value for row in range(6, 12)], dtype=float)
        sems = np.asarray([workbook[figure7_sheet].cell(row, mean_column + 1).value for row in range(6, 12)], dtype=float)
        counts = np.asarray([workbook[figure7_sheet].cell(row, mean_column + 2).value for row in range(6, 12)], dtype=int)
        initial = [float(means[0]), 1.0, float(means[-1]), 1.0]
        parameters, covariance = curve_fit(
            four_parameter_logistic,
            doses,
            means,
            p0=initial,
            bounds=([-100.0, 0.1, 0.0, 1e-5], [100.0, 10.0, 1000.0, 100.0]),
            maxfev=100000,
        )
        fitted = four_parameter_logistic(doses, *parameters)
        residual_sum_squares = float(np.sum((means - fitted) ** 2))
        total_sum_squares = float(np.sum((means - np.mean(means)) ** 2))
        standard_errors = np.sqrt(np.diag(covariance))
        degrees_freedom = len(doses) - len(parameters)
        critical_t = float(stats.t.ppf(0.975, degrees_freedom))
        parameter_names = ['bottom', 'hill', 'top', 'ec50_uM']
        parameter_output = {}
        for parameter_name, value, standard_error in zip(parameter_names, parameters, standard_errors):
            parameter_output[parameter_name] = {
                'estimate': float(value),
                'se_descriptive': float(standard_error),
                'ci95_descriptive': [float(value - critical_t * standard_error), float(value + critical_t * standard_error)],
            }
        figure7_fits[name] = {
            'parameters': parameter_output,
            'r_squared': float(1 - residual_sum_squares / total_sum_squares),
            'residual_df': degrees_freedom,
            'doses_uM': doses.tolist(),
            'means': means.tolist(),
            'sems': sems.tolist(),
            'counts': counts.tolist(),
        }
        if np.all(sems > 0):
            weighted_parameters, weighted_covariance = curve_fit(
                four_parameter_logistic,
                doses,
                means,
                p0=parameters,
                sigma=sems,
                absolute_sigma=False,
                bounds=([-100.0, 0.1, 0.0, 1e-5], [100.0, 10.0, 1000.0, 100.0]),
                maxfev=100000,
            )
            figure7_fits[name]['sem_weighted_sensitivity'] = {
                parameter_name: float(value)
                for parameter_name, value in zip(parameter_names, weighted_parameters)
            }
        else:
            figure7_fits[name]['sem_weighted_sensitivity'] = {
                'status': 'not fit because one or more supplied SEMs are zero'
            }
        for dose, mean, sem, count in zip(doses, means, sems, counts):
            figure7_dose_rows.append({
                'construct': name,
                'forskolin_uM': float(dose),
                'mean_delta_Isc': float(mean),
                'sem': float(sem),
                'n': int(count),
            })
    results['figure7_forskolin_dose_response'] = figure7_fits

    uniprot = json.loads(UNIPROT.read_text())
    sequence = uniprot['sequence']['value']
    structure = PDBParser(QUIET=True).get_structure('6O2P', str(PDB))
    model = structure[0]
    chain = model['A']
    ligand = chain[('H_VX7', 1512, ' ')]
    ligand_atoms = [atom for atom in ligand if atom.element != 'H']
    residue312 = chain[312]
    all_atom_distance = min(
        float(np.linalg.norm(protein_atom.coord - ligand_atom.coord))
        for protein_atom in residue312
        if protein_atom.element != 'H'
        for ligand_atom in ligand_atoms
    )
    ca_distance = min(
        float(np.linalg.norm(residue312['CA'].coord - ligand_atom.coord))
        for ligand_atom in ligand_atoms
    )
    contact_residues = []
    for residue in chain:
        if residue.id[0] != ' ':
            continue
        distance, protein_atom_name, ligand_atom_name = min(
            (
                float(np.linalg.norm(protein_atom.coord - ligand_atom.coord)),
                protein_atom.name,
                ligand_atom.name,
            )
            for protein_atom in residue
            if protein_atom.element != 'H'
            for ligand_atom in ligand_atoms
        )
        if distance <= 5.0:
            contact_residues.append({
                'residue': residue.id[1],
                'name': residue.resname,
                'minimum_distance_A': distance,
                'protein_atom': protein_atom_name,
                'ligand_atom': ligand_atom_name,
            })
    cif = MMCIF2Dict(str(CIF))
    features_near_312 = []
    for feature in uniprot.get('features', []):
        start = feature['location']['start'].get('value')
        end = feature['location']['end'].get('value')
        if start is not None and end is not None and start <= 330 and end >= 290:
            features_near_312.append({
                'type': feature['type'],
                'start': start,
                'end': end,
                'description': feature.get('description'),
            })
    results['structure_and_sequence'] = {
        'uniprot_accession': uniprot['primaryAccession'],
        'uniprot_id': uniprot['uniProtkbId'],
        'sequence_length': len(sequence),
        'residue_312': sequence[311],
        'residues_300_325': {str(index): sequence[index - 1] for index in range(300, 326)},
        'features_near_312': features_near_312,
        'pdb_entry': '6O2P',
        'title': cif['_struct.title'][0],
        'method': cif['_exptl.method'][0],
        'resolution_A': float(cif['_em_3d_reconstruction.resolution'][0]),
        'chain_A_construct_differences': 'UniProt P13569 residues 1-1480; Q1371 engineered mutation; residues 1481-1489 expression tag.',
        'ligand': {'component': 'VX7', 'name': 'ivacaftor', 'formula': 'C24 H28 N2 O3'},
        'residue_312_to_VX7_minimum_heavy_atom_distance_A': all_atom_distance,
        'residue_312_CA_to_VX7_minimum_distance_A': ca_distance,
        'protein_residues_within_5A_of_VX7': sorted(contact_residues, key=lambda item: item['residue']),
        'interpretation_limit': '6O2P is not F312del. Contact distances describe the WT-like structure and do not measure F312del binding.',
    }

    figure4_rows = []
    for endpoint, output in figure4_endpoints.items():
        figure4_rows.append({
            'endpoint': endpoint,
            'F312del_n': output['F312del']['n'],
            'F312del_mean': output['F312del']['mean'],
            'F312del_sd': output['F312del']['sd'],
            'WT_n': output['WT']['n'],
            'WT_mean': output['WT']['mean'],
            'WT_sd': output['WT']['sd'],
            'difference': output['comparison']['difference'],
            'ci95_low': output['comparison']['ci95'][0],
            'ci95_high': output['comparison']['ci95'][1],
            'welch_p': output['comparison']['welch_p'],
            'bh_q': output['comparison']['bh_q_across_figure4'],
            'relative_change': output['relative_change'],
        })
    write_csv(ANALYSIS / 'figure4_effects.csv', figure4_rows)
    write_csv(ANALYSIS / 'figure5_dose_summary.csv', [
        {
            'endpoint': endpoint,
            'label': dose['label'],
            'n': dose['summary']['n'],
            'mean': dose['summary']['mean'],
            'sd': dose['summary']['sd'],
            'sem': dose['summary']['sem'],
            'difference_to_control': dose.get('comparison_to_control', {}).get('difference'),
            'ci95_low': dose.get('comparison_to_control', {}).get('ci95', [None])[0],
            'ci95_high': dose.get('comparison_to_control', {}).get('ci95', [None, None])[1],
            'welch_p_to_control': dose.get('comparison_to_control', {}).get('welch_p'),
            'ratio_to_control': dose.get('ratio_to_control'),
        }
        for endpoint, output in figure5.items()
        for dose in output['doses']
    ])
    write_csv(ANALYSIS / 'figure7_dose_response.csv', figure7_dose_rows)
    write_csv(ANALYSIS / 'figure7_fits.csv', [
        {
            'construct': name,
            'bottom': output['parameters']['bottom']['estimate'],
            'hill': output['parameters']['hill']['estimate'],
            'top': output['parameters']['top']['estimate'],
            'ec50_uM': output['parameters']['ec50_uM']['estimate'],
            'ec50_se_descriptive': output['parameters']['ec50_uM']['se_descriptive'],
            'ec50_ci95_low_descriptive': output['parameters']['ec50_uM']['ci95_descriptive'][0],
            'ec50_ci95_high_descriptive': output['parameters']['ec50_uM']['ci95_descriptive'][1],
            'r_squared': output['r_squared'],
            'residual_df': output['residual_df'],
        }
        for name, output in figure7_fits.items()
    ])
    write_csv(ANALYSIS / 'structure_contacts.csv', results['structure_and_sequence']['protein_residues_within_5A_of_VX7'])
    (ANALYSIS / 'results.json').write_text(json.dumps(results, indent=2, sort_keys=True) + '\n')
    print(json.dumps(results, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
