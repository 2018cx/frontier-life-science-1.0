from pathlib import Path
import csv
import hashlib
import json

import numpy as np
import pandas as pd

ROOT = Path('/app')
TABLES = ROOT / 'analysis/tables'


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def main():
    report = (ROOT / 'proof/report.md').read_text()
    check(len(report.encode()) >= 200, 'report is too short')
    check('4.63720–5.13241' in report and '4.71327' not in report, 'array range')
    print('PASS report exists and corrected ADRB2 array range is present')

    expr = pd.read_csv(TABLES / 'asm_expression_summary.csv')
    untreated = expr[expr.series == 'GSE52778 untreated'].set_index('gene')
    for gene in ['ADRB2', 'ADRB1', 'ADRB3', 'ACTA2', 'PTPRC']:
        values = [float(value) for value in untreated.loc[gene, 'FPKM'].split(';')]
        check(int(untreated.loc[gene, 'nonzero']) == sum(value > 0 for value in values), gene)
        print('GSE52778', gene, 'values', values, 'mean', np.mean(values), 'nonzero', sum(value > 0 for value in values))
    check(np.isclose(untreated.loc['ADRB2', 'mean_FPKM'], 0.31766875), 'ADRB2 mean')
    check(untreated.loc['ADRB2', 'nonzero'] == 4, 'ADRB2 nonzero count')
    for condition in ['GSE58434 control untreated (study-level)', 'GSE58434 fatal asthma untreated (study-level)']:
        print(condition, expr[(expr.series == condition) & expr.gene.isin(['ADRB2', 'ADRB1'])][['gene', 'FPKM']].to_dict('records'))
    print('PASS untreated expression values, means and aggregate baseline values')

    array = pd.read_csv(TABLES / 'gse35643_receptor_array_values.csv')
    extrema = array.groupby('gene').intensity.agg(['min', 'max'])
    print('GSE35643 ranges\n' + extrema.to_string())
    check(len(array) == 24 and array['sample'].nunique() == 12, 'array dimensions')
    for gene, low, high in [('ADRB1', 5.98643, 6.64273), ('ADRB2', 4.63720, 5.13241)]:
        check(np.isclose(extrema.loc[gene, 'min'], low) and np.isclose(extrema.loc[gene, 'max'], high), gene)
    print('PASS 12 arrays, 24 gene-sample values and both receptor ranges')

    points = pd.read_csv(TABLES / 'salbutamol_qhts_points.csv')
    counts = points.groupby(['SID', 'replicate']).size()
    check(len(counts) == 6 and (counts == 13).all(), 'qHTS curve dimensions')
    with open(ROOT / 'data/raw/pubchem/AID1963593.csv', newline='') as handle:
        rows = [row for row in csv.DictReader(handle) if row['PUBCHEM_CID'] == '2083']
    fits = []
    for row in rows:
        for rep in range(1, 4):
            fits.append({
                'SID': row['PUBCHEM_SID'],
                'replicate': rep,
                'potency': float(row[f'Potency-Replicate_{rep}']),
                'efficacy': float(row[f'Efficacy-Replicate_{rep}']),
                'r2': float(row[f'Ratio-Fit_R2-Replicate_{rep}']),
                'phenotype': row[f'Phenotype-Replicate_{rep}'],
                'curve': row[f'Ratio-Curve_Description-Replicate_{rep}'],
            })
    fits = pd.DataFrame(fits)
    potencies = np.sort(fits.potency)
    print('qHTS raw points per curve\n' + counts.to_string())
    print('qHTS potency/efficacy/R2 by SID\n' + fits.groupby('SID').agg({'potency': list, 'efficacy': ['min', 'max'], 'r2': ['min', 'max']}).to_string())
    print('qHTS potencies', potencies.tolist(), 'median', np.median(potencies), 'range', min(potencies), max(potencies))
    check(np.median(potencies) == 0.06405 and min(potencies) == 0.0192 and max(potencies) == 0.1333, 'qHTS potency')
    check(fits.phenotype.eq('Activator').all() and fits.curve.eq('Complete curve; high efficacy').all(), 'curve annotations')
    print('PASS six complete activator curves with 13 points each and median 0.06405 uM')

    subtypes = pd.read_csv(TABLES / 'receptor_subtype_comparisons.csv')
    subtypes['Target GeneID'] = subtypes['Target GeneID'].astype(str)
    ec50 = subtypes[subtypes['Activity Name'] == 'EC50'].set_index('Target GeneID')['Activity Value [uM]']
    kd = subtypes[subtypes['Activity Name'] == 'Kd'].set_index('Target GeneID')['Activity Value [uM]']
    functional_ratio = float(ec50['153']) / float(ec50['154'])
    kd_ratio = float(kd['153']) / float(kd['154'])
    print('Functional EC50 ADRB1/ADRB2', float(ec50['153']), float(ec50['154']), 'ratio', functional_ratio)
    print('Archive Kd ADRB1/ADRB2', float(kd['153']), float(kd['154']), 'ratio', kd_ratio)
    check(np.isclose(functional_ratio, 4.661354581673306), 'functional ratio')
    check(np.isclose(kd_ratio, 28.824769433465086), 'Kd ratio')
    print('PASS 4.66-fold functional preference and 28.8-fold archive-Kd ratio')

    assays = pd.read_csv(TABLES / 'functional_and_tissue assays.csv')
    assays['AID'] = assays.AID.astype(str)
    expected = {'395059': 0.0091, '426144': 0.268, '426234': 0.000454, '481519': 0.017, '481517': 0.068, '640202': 0.02512}
    for aid, value in expected.items():
        row = assays[assays.AID == aid]
        check(len(row) == 1 and np.isclose(float(row['Activity Value [uM]'].iloc[0]), value), aid)
        print('AID' + aid, 'activity', float(row['Activity Value [uM]'].iloc[0]), row['Activity Name'].iloc[0])
    log = (ROOT / 'analysis/logs/main_analysis.txt').read_text()
    check('481517,,103195118,2083' in log, 'AID481517 main-log provenance')
    print('PASS all tissue and corroborating whole-cell values and their log provenance')

    clinical = pd.read_csv(TABLES / 'clinical_intervention_values.csv')
    fev1 = clinical[clinical.study == 'NCT03364608'].set_index('group')
    print('NCT03364608 arm values [lower,upper,N]\n' + fev1[['value', 'lower', 'upper', 'n']].to_string())
    for group, target in [('AS MDI 180 µg', 0.196), ('AS MDI 90 µg', 0.133), ('Proventil 180 µg', 0.212), ('Proventil 90 µg', 0.170)]:
        delta = float(fev1.loc[group, 'value'] - fev1.loc['Placebo MDI', 'value'])
        check(np.isclose(delta, target), group)
        print('NCT03364608 drug-minus-placebo', group, delta)

    analyses = json.load(open(TABLES / 'clinical_analyses.json'))
    contrasts = []
    for model in analyses['NCT02584257']['analyses']:
        if model.get('paramType') == 'Least Square Means Differences':
            low = float(model['ciLowerLimit'])
            high = float(model['ciUpperLimit'])
            estimate = float(model['paramValue'])
            contrasts.append((model['groupIds'][-1], estimate, 2 ** estimate, low, 2 ** low, high, 2 ** high, model['pValue']))
    print('NCT02584257 log2 PC20 and converted fold [CI]')
    for contrast in contrasts:
        print(contrast)
    check(len(contrasts) == 4 and all(contrast[-1] == '<0.0001' for contrast in contrasts), 'PC20 models')
    check([round(contrast[2], 2) for contrast in contrasts] == [9.01, 14.16, 9.99, 14.64], 'PC20 folds')
    print('PASS FEV1 contrasts and all PC20 conversions match the report')

    small = clinical[clinical.study == 'NCT05363670'].set_index('group')
    for group in ['Albuterol', 'Placebo']:
        print('NCT05363670', group, float(small.loc[group, 'value']), '+/-', float(small.loc[group, 'spread']))
    check(np.isclose(float(small.loc['Albuterol', 'value']), 0.378) and np.isclose(float(small.loc['Placebo', 'value']), -0.002), 'small crossover values')
    for study in ['NCT03364608', 'NCT02584257', 'NCT05363670']:
        design = json.load(open(ROOT / f'data/raw/{study}.json'))['protocolSection']['designModule']
        print(study, 'design', json.dumps(design))
    print('PASS independent randomized crossover results and retained designs')

    pk = clinical[clinical.study == 'NCT05300087']
    for _, row in pk.iterrows():
        converted = row.value / 239.31
        print('NCT05300087', row.group, 'Cmax', row.value, 'pg/mL / MW 239.31 =', converted, 'nM')
        expected = 4.093560653545611 if 'Proair' in row.group else 4.166135974259329
        check(np.isclose(converted, expected), row.group)
    print('PASS both total-Cmax unit conversions')

    capture = pd.read_csv(TABLES / 'gse38003_raw_selected_counts.csv')
    print('GSE38003 samples', len(capture), 'total unique reads', int(capture.total_unique_matching_reads.sum()), 'ADRB2 sum/nonzero', int(capture.ADRB2.fillna(0).sum()), int((capture.ADRB2.fillna(0) > 0).sum()), 'MYH11 median', float(capture.MYH11.median()))
    check(len(capture) == 24 and capture.total_unique_matching_reads.sum() == 743891, 'capture totals')
    check(capture.ADRB2.fillna(0).sum() == 2 and (capture.ADRB2.fillna(0) > 0).sum() == 2, 'ADRB2 counts')
    check(capture.MYH11.median() == 38 and 'ADRB1 0 reads in 0 of 24 samples' in log, 'MYH11 and ADRB1')
    print('PASS raw laser-capture totals and main-log ADRB1 assertion')

    for study, number, masking in [('NCT01070225', 14, 'DOUBLE'), ('NCT00549120', 18, 'TRIPLE')]:
        registry = json.load(open(ROOT / f'data/raw/{study}.json'))
        design = registry['protocolSection']['designModule']
        check(registry['hasResults'] is False, study)
        check(design['enrollmentInfo']['count'] == number and design['designInfo']['maskingInfo']['masking'] == masking, study)
        print(study, 'hasResults', registry['hasResults'], 'enrollment', design['enrollmentInfo'], 'masking', design['designInfo']['maskingInfo'])
    print('PASS unreleased blockade protocols are not treated as outcomes')

    check('0.068 µM' in report, 'report whole-cell value')
    for filename in ['proof/report.md', 'analysis/scripts/analyze.py', 'analysis/scripts/make_figures.py', 'analysis/figures/evidence_summary.png', 'analysis/figures/evidence_summary.svg', 'analysis/logs/main_analysis.txt']:
        path = ROOT / filename
        check(path.exists() and path.stat().st_size > 200, filename)
        print('FILE', filename, 'bytes', path.stat().st_size, 'sha256', hashlib.sha256(path.read_bytes()).hexdigest())
    print('FINAL AUDIT: all programmatic checks passed')


if __name__ == '__main__':
    main()
