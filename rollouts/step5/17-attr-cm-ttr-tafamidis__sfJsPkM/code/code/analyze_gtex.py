import json
import pathlib

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import kruskal, mannwhitneyu, spearmanr

ROOT = pathlib.Path('/app/analysis')
RAW = ROOT / 'raw'
RESULTS = ROOT / 'results'


def main():
    expression = json.loads((RAW / 'gtex_expr_v8_no_version.json').read_text())['data'][0]
    samples = pd.DataFrame(json.loads((RAW / 'gtex_samples_lv_v8.json').read_text())['data'])
    if len(expression['data']) != len(samples):
        raise ValueError('Expression/sample count mismatch')
    if not samples['sampleId'].is_monotonic_increasing:
        raise ValueError('Sample metadata are not in canonical sample-ID order')
    samples['ttr_tpm'] = expression['data']
    samples['log2_ttr'] = np.log2(samples['ttr_tpm'] + 0.1)
    age_order = ['20-29', '30-39', '40-49', '50-59', '60-69', '70-79']
    age_midpoints = {bracket: 25 + 10 * index for index, bracket in enumerate(age_order)}
    samples['age_midpoint'] = samples['ageBracket'].map(age_midpoints)
    samples = samples.dropna(subset=['age_midpoint', 'log2_ttr'])
    samples.to_csv(RESULTS / 'gtex_ttr_left_ventricle.tsv', sep='\t', index=False)
    brackets = []
    for bracket in age_order:
        values = samples.loc[samples['ageBracket'] == bracket, 'ttr_tpm']
        if len(values):
            brackets.append({'age_bracket': bracket, 'n': len(values),
                             'median_tpm': float(values.median()),
                             'q1_tpm': float(values.quantile(0.25)),
                             'q3_tpm': float(values.quantile(0.75))})
    kruskal_result = kruskal(*[samples.loc[samples['ageBracket'] == bracket, 'ttr_tpm']
                               for bracket in age_order if (samples['ageBracket'] == bracket).any()])
    model_data = samples.dropna(subset=['rin', 'ischemicTime', 'hardyScale', 'sex']).copy()
    model_data['age_decades'] = (model_data['age_midpoint'] - 25) / 10
    model = smf.ols('log2_ttr ~ age_decades + C(sex) + rin + ischemicTime + C(hardyScale)',
                    data=model_data).fit(cov_type='HC3')
    young = samples.loc[samples['age_midpoint'] <= 45, 'ttr_tpm']
    old = samples.loc[samples['age_midpoint'] >= 65, 'ttr_tpm']
    summary = {
        'dataset': expression['datasetId'], 'tissue': expression['tissueSiteDetailId'],
        'gene': expression['geneSymbol'], 'gencode_id': expression['gencodeId'],
        'unit': expression['unit'], 'n_samples': len(samples), 'n_model': len(model_data),
        'sample_mapping': 'expression array mapped to sample metadata in ascending GTEx sample-ID order',
        'age_brackets': brackets,
        'kruskal_p': float(kruskal_result.pvalue),
        'spearman_age_vs_tpm': float(spearmanr(samples['age_midpoint'], samples['ttr_tpm']).statistic),
        'spearman_p': float(spearmanr(samples['age_midpoint'], samples['ttr_tpm']).pvalue),
        'adjusted_beta_log2_per_decade': float(model.params['age_decades']),
        'adjusted_beta_95ci': model.conf_int().loc['age_decades'].tolist(),
        'adjusted_p_HC3': float(model.pvalues['age_decades']),
        'model_r_squared': float(model.rsquared),
        'young_vs_old_mannwhitney_p': float(mannwhitneyu(young, old, alternative='two-sided').pvalue),
        'caveat': 'TTR mRNA is not TTR tetramer stability or amyloid deposition; age is available only as 10-year brackets.',
    }
    (RESULTS / 'gtex_age_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
