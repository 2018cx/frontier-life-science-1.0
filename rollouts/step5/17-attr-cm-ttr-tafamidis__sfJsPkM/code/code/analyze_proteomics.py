import json
import pathlib
import re

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

ROOT = pathlib.Path('/app/analysis')
RAW = ROOT / 'raw'
RESULTS = ROOT / 'results'


def bootstrap_median_difference(first, second, n_boot=10000, seed=42):
    rng = np.random.default_rng(seed)
    first = np.asarray(first)
    second = np.asarray(second)
    differences = np.empty(n_boot)
    for index in range(n_boot):
        differences[index] = (np.median(rng.choice(first, len(first), replace=True))
                              - np.median(rng.choice(second, len(second), replace=True)))
    return np.quantile(differences, [0.025, 0.975]).tolist()


def cardiac_proteomics():
    report = pd.read_excel(RAW / 'pride_PXD058715_report.xlsx')
    metadata = pd.read_excel(RAW / 'pride_PXD058715_metadata.xlsx')
    metadata['run_key'] = metadata['Raw_Filename'].str.replace(r'\.d\.tar$', '.d', regex=True)
    metadata_by_run = metadata.set_index('run_key')
    quantity_columns = {}
    count_columns = {}
    for column in report.columns:
        match = re.match(r'^\[\d+\] (.+)\.d\.PG\.(Quantity|NrOfStrippedSequencesMeasured)$', column)
        if match:
            target = quantity_columns if match.group(2) == 'Quantity' else count_columns
            target[match.group(1) + '.d'] = column
    ttr_rows = report[report['PG.Genes'].fillna('').str.split(';').apply(lambda values: 'TTR' in values)]
    if len(ttr_rows) != 1:
        raise ValueError(f'Expected one TTR protein group, found {len(ttr_rows)}')
    ttr = ttr_rows.iloc[0]
    sample_rows = []
    for run_key, column in quantity_columns.items():
        if run_key not in metadata_by_run.index:
            continue
        quantity = pd.to_numeric(ttr[column], errors='coerce')
        run_values = pd.to_numeric(report[column], errors='coerce')
        positive = run_values[run_values > 0]
        run_median = float(positive.median()) if len(positive) else np.nan
        count_column = count_columns.get(run_key)
        sample_rows.append({
            'run_key': run_key, 'sample_name': metadata_by_run.loc[run_key, 'Sample_Name'],
            'case_type': metadata_by_run.loc[run_key, 'Case_Type'],
            'ttr_quantity': quantity, 'run_median_positive_quantity': run_median,
            'ttr_log2_ratio_to_run_median': np.log2((quantity + 1) / (run_median + 1)),
            'ttr_stripped_sequences': pd.to_numeric(ttr[count_column], errors='coerce') if count_column else np.nan,
        })
    samples = pd.DataFrame(sample_rows)
    samples.to_csv(RESULTS / 'cardiac_ttr_quantification.tsv', sep='\t', index=False)
    groups = {}
    for case_type, frame in samples.groupby('case_type'):
        values = frame['ttr_log2_ratio_to_run_median'].dropna()
        groups[case_type] = {
            'n_samples': len(frame), 'n_ttr_detected': int((frame['ttr_quantity'] > 0).sum()),
            'median_log2_ratio': float(values.median()), 'q1': float(values.quantile(0.25)),
            'q3': float(values.quantile(0.75)), 'median_stripped_sequences': float(frame['ttr_stripped_sequences'].median()),
        }
    attr = samples[samples['case_type'] == 'ATTR']['ttr_log2_ratio_to_run_median'].dropna()
    al = samples[samples['case_type'] == 'AL']['ttr_log2_ratio_to_run_median'].dropna()
    test = mannwhitneyu(attr, al, alternative='two-sided')
    auc = float(test.statistic / (len(attr) * len(al)))
    comparison = {
        'ATTR_minus_AL_median_log2_ratio': float(attr.median() - al.median()),
        'bootstrap_95ci': bootstrap_median_difference(attr, al),
        'mannwhitney_u': float(test.statistic), 'mannwhitney_p': float(test.pvalue),
        'rank_auc_ATTR_gt_AL': auc,
    }
    summary = {'protein_group': ttr['PG.ProteinGroups'], 'gene': ttr['PG.Genes'],
               'description': ttr['PG.ProteinDescriptions'], 'quantity_runs_matched': len(samples),
               'groups': groups, 'ATTR_vs_AL': comparison,
               'caveat': 'AL is a disease control, not healthy myocardium; protein quantities are bulk-tissue measurements.'}
    (RESULTS / 'cardiac_proteomics_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    return summary


def read_hdx(variant):
    path = RAW / f'pride_PXD071902_{variant}.xlsx'
    raw = pd.read_excel(path, header=None)
    rows = []
    for row_index in range(2, len(raw)):
        base = raw.iloc[row_index]
        if pd.isna(base[0]):
            continue
        for block in range(10):
            start = 7 + 6 * block
            timepoint = str(raw.iloc[0, start])
            percent = pd.to_numeric(base[start + 3], errors='coerce')
            confidence = base[start + 5]
            if pd.notna(percent) and confidence in {'High', 'Medium'}:
                rows.append({'state': str(base[0]), 'start': int(base[1]), 'end': int(base[2]),
                             'sequence': str(base[3]), 'charge': int(base[5]),
                             'timepoint': timepoint, 'percent_d': float(percent)})
    long = pd.DataFrame(rows)
    replicates = long.groupby(['state', 'start', 'end', 'sequence', 'charge', 'timepoint'],
                              as_index=False)['percent_d'].mean()
    peptides = replicates.groupby(['state', 'start', 'end', 'sequence', 'timepoint'],
                                  as_index=False)['percent_d'].mean()
    peptides.to_csv(RESULTS / f'hdx_{variant}_peptides.tsv', sep='\t', index=False)
    return peptides


def compare_states(first, second, first_state, second_state):
    first = first[first['state'] == first_state]
    second = second[second['state'] == second_state]
    keys = ['start', 'end', 'sequence', 'timepoint']
    merged = first.merge(second, on=keys, suffixes=('_first', '_second'))
    merged['delta'] = merged['percent_d_second'] - merged['percent_d_first']
    return merged


def hdx_analysis():
    from scipy.stats import false_discovery_control, wilcoxon

    wt = read_hdx('WT')
    v30m = read_hdx('V30M')
    v122i = read_hdx('V122I')
    comparisons = {
        'V30M_minus_WT': (wt, v30m, 'TTR_WT', 'TTR_V30M'),
        'WT_M23_minus_WT': (wt, wt, 'TTR_WT', 'TTR_M23'),
        'V30M_M23_minus_V30M': (v30m, v30m, 'TTR_V30M', 'V30M+M23'),
        'WT_tolcapone_minus_WT': (wt, wt, 'TTR_WT', 'TTR_WT_Tol'),
        'V30M_tolcapone_minus_V30M': (v30m, v30m, 'TTR_V30M', 'V30M+Tolcopone'),
    }
    summary = {}
    for name, arguments in comparisons.items():
        merged = compare_states(*arguments)
        timepoint_rows = []
        for timepoint, frame in merged.groupby('timepoint', sort=False):
            if len(frame) >= 5:
                pvalue = float(wilcoxon(frame['delta'], alternative='two-sided').pvalue)
            else:
                pvalue = np.nan
            timepoint_rows.append({'timepoint': timepoint, 'n_peptides': len(frame),
                                   'median_delta_percent_d': float(frame['delta'].median()),
                                   'mean_delta_percent_d': float(frame['delta'].mean()),
                                   'wilcoxon_p': pvalue})
        pvalues = [row['wilcoxon_p'] for row in timepoint_rows]
        qvalues = false_discovery_control(pvalues, method='bh') if np.all(np.isfinite(pvalues)) else pvalues
        for row, qvalue in zip(timepoint_rows, qvalues):
            row['bh_q'] = float(qvalue)
        per_peptide = merged.groupby(['start', 'end', 'sequence'])['delta'].median().reset_index()
        summary[name] = {'timepoints': timepoint_rows,
                         'overall_median_delta_percent_d': float(per_peptide['delta'].median()),
                         'overall_wilcoxon_p': float(wilcoxon(per_peptide['delta']).pvalue),
                         'n_peptides_overall': len(per_peptide)}
        merged.to_csv(RESULTS / f'hdx_comparison_{name}.tsv', sep='\t', index=False)
    for stabilizer, mutant_name, control_name in [
            ('M23', 'V30M_M23_minus_V30M', 'WT_M23_minus_WT'),
            ('tolcapone', 'V30M_tolcapone_minus_V30M', 'WT_tolcapone_minus_WT')]:
        mutant_effect = compare_states(*comparisons[mutant_name])
        control_effect = compare_states(*comparisons[control_name])
        keys = ['start', 'end', 'sequence', 'timepoint']
        merged = mutant_effect.merge(control_effect, on=keys, suffixes=('_mutant', '_control'))
        merged['delta'] = merged['delta_mutant'] - merged['delta_control']
        timepoint_rows = []
        for timepoint, frame in merged.groupby('timepoint', sort=False):
            timepoint_rows.append({'timepoint': timepoint, 'n_peptides': len(frame),
                                   'median_delta_percent_d': float(frame['delta'].median()),
                                   'wilcoxon_p': float(wilcoxon(frame['delta']).pvalue)})
        qvalues = false_discovery_control([row['wilcoxon_p'] for row in timepoint_rows], method='bh')
        for row, qvalue in zip(timepoint_rows, qvalues):
            row['bh_q'] = float(qvalue)
        summary[f'{stabilizer}_difference_in_differences'] = {
            'timepoints': timepoint_rows,
            'overall_median_delta_percent_d': float(merged.groupby(['start', 'end', 'sequence'])['delta'].median().median()),
            'interpretation': 'positive means a larger uptake decrease in V30M than WT; negative means a smaller decrease',
        }
        merged.to_csv(RESULTS / f'hdx_comparison_{stabilizer}_difference_in_differences.tsv', sep='\t', index=False)
    interface = set(json.loads((RESULTS / 'variant_summary.json').read_text())['tetramer_interface_residues'])
    mutant_comparison = compare_states(*comparisons['V30M_minus_WT'])
    per_peptide = mutant_comparison.groupby(['start', 'end', 'sequence'])['delta'].median().reset_index()
    per_peptide['overlaps_interface'] = per_peptide.apply(
        lambda row: any(number in interface for number in range(int(row['start']), int(row['end']) + 1)), axis=1)
    region_test = mannwhitneyu(per_peptide.loc[per_peptide['overlaps_interface'], 'delta'],
                               per_peptide.loc[~per_peptide['overlaps_interface'], 'delta'],
                               alternative='two-sided')
    summary['V30M_interface_region_test'] = {
        'n_interface_peptides': int(per_peptide['overlaps_interface'].sum()),
        'n_noninterface_peptides': int((~per_peptide['overlaps_interface']).sum()),
        'median_delta_interface': float(per_peptide.loc[per_peptide['overlaps_interface'], 'delta'].median()),
        'median_delta_noninterface': float(per_peptide.loc[~per_peptide['overlaps_interface'], 'delta'].median()),
        'mannwhitney_p': float(region_test.pvalue),
    }
    summary['V122I_note'] = 'The V122I workbook uses generic Protein State 1/2/3 labels; it was not used to assign drug identity.'
    (RESULTS / 'hdx_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    return summary


def main():
    cardiac = cardiac_proteomics()
    hdx = hdx_analysis()
    print(json.dumps({'cardiac': cardiac, 'hdx': hdx}, indent=2))


if __name__ == '__main__':
    main()
