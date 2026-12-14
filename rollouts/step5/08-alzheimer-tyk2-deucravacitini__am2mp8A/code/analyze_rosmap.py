import json
import re

import numpy as np
import pandas as pd
import pyreadr
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

from common import GENE_SETS, LOGS, PROCESSED, RAW, TABLES

expression = next(iter(pyreadr.read_r(RAW / 'CoExpROSMAP_expression.rds').values()))
key = pd.read_csv(RAW / 'CoExpROSMAP_IDkey.csv')[['projid', 'mrna_id']].dropna().drop_duplicates()
clinical = pd.read_csv(RAW / 'CoExpROSMAP_clinical.csv')

id_map = dict(zip(key['mrna_id'], key['projid']))
participant_ids = []
for sample_id in expression.index:
    if sample_id in id_map:
        participant_ids.append(id_map[sample_id])
    else:
        participant_ids.append(id_map.get(re.sub(r'_\d$', '', sample_id)))

metadata = clinical.set_index('projid').reindex(pd.Index(participant_ids, name='projid')).reset_index()
metadata['mrna_sample_id'] = expression.index
metadata['AD'] = (metadata['cogdx'] == 4).astype(int)
metadata['control'] = (metadata['cogdx'] == 1).astype(int)
metadata['age_death_num'] = pd.to_numeric(metadata['age_death'].astype(str).str.replace('+', '', regex=False), errors='coerce')
metadata['age_censored'] = metadata['age_death'].astype(str).str.endswith('+').astype(int)
metadata['pmi_num'] = pd.to_numeric(metadata['pmi'], errors='coerce')

analysis_metadata = metadata.loc[(metadata['AD'] == 1) | (metadata['control'] == 1)].copy()
analysis_metadata.to_csv(TABLES / 'rosmap_analysis_metadata.tsv', sep='\t', index=False)

gene_map = pd.read_csv(PROCESSED / 'ensembl110_gene_map.tsv', sep='\t', names=['gene_id', 'symbol'])
gene_map = gene_map.drop_duplicates('gene_id').set_index('gene_id')['symbol']
expression_symbols = expression.copy()
expression_symbols.columns = expression_symbols.columns.map(gene_map)
expression_symbols = expression_symbols.loc[:, expression_symbols.columns.notna()]
expression_symbols = expression_symbols.loc[:, ~expression_symbols.columns.duplicated()]
expression_symbols = expression_symbols.loc[analysis_metadata['mrna_sample_id']]
expression_symbols.to_pickle(PROCESSED / 'rosmap_symbol_expression.pkl')

base_covariates = 'age_death_num + age_censored + msex + C(study) + pmi_num'
pathology_covariates = ' + braaksc + C(ceradsc)'
apoe_covariates = pathology_covariates + ' + C(apoe_genotype)'

def fit_score(score, label, adjustment, metadata_frame=None):
    if metadata_frame is None:
        metadata_frame = analysis_metadata
    frame = metadata_frame[['AD', 'age_death_num', 'age_censored', 'msex', 'study', 'pmi_num', 'braaksc', 'ceradsc', 'apoe_genotype']].copy()
    frame['score'] = np.asarray(score)
    frame = frame.dropna()
    if frame.empty:
        return {'label': label, 'adjustment': adjustment, 'n': 0, 'ad_n': 0, 'control_n': 0, 'ad_coef': np.nan, 'se_hc3': np.nan, 'ci_low': np.nan, 'ci_high': np.nan, 'p_hc3': np.nan, 'ad_mean': np.nan, 'control_mean': np.nan}
    formula = f'score ~ AD + {adjustment}'
    model = smf.ols(formula, data=frame).fit(cov_type='HC3')
    term = 'AD'
    return {
        'label': label,
        'adjustment': adjustment,
        'n': int(model.nobs),
        'ad_n': int(frame['AD'].sum()),
        'control_n': int((1 - frame['AD']).sum()),
        'ad_coef': float(model.params[term]),
        'se_hc3': float(model.bse[term]),
        'ci_low': float(model.conf_int().loc[term, 0]),
        'ci_high': float(model.conf_int().loc[term, 1]),
        'p_hc3': float(model.pvalues[term]),
        'ad_mean': float(frame.loc[frame['AD'] == 1, 'score'].mean()),
        'control_mean': float(frame.loc[frame['AD'] == 0, 'score'].mean()),
    }

rows = []
scores = {}
for set_name, symbols in GENE_SETS.items():
    present = [symbol for symbol in symbols if symbol in expression_symbols.columns]
    score = expression_symbols[present].mean(axis=1)
    scores[set_name] = score
    rows.append(fit_score(score, set_name, '1'))
    rows.append(fit_score(score, set_name, base_covariates))
    rows.append(fit_score(score, set_name, base_covariates + pathology_covariates))
    rows.append(fit_score(score, set_name, base_covariates + apoe_covariates))

selected_symbols = ['TYK2', 'JAK1', 'JAK2', 'JAK3', 'STAT1', 'STAT2', 'IRF7', 'IRF9', 'IFNB1', 'IFIT1', 'ISG15', 'MX1', 'OAS1', 'RSAD2', 'USP18', 'TARDBP']
for symbol in selected_symbols:
    if symbol not in expression_symbols.columns:
        continue
    rows.append(fit_score(expression_symbols[symbol], symbol, '1'))
    rows.append(fit_score(expression_symbols[symbol], symbol, base_covariates))
    rows.append(fit_score(expression_symbols[symbol], symbol, base_covariates + pathology_covariates))
    rows.append(fit_score(expression_symbols[symbol], symbol, base_covariates + apoe_covariates))

results = pd.DataFrame(rows)
results['fdr_within_adjustment'] = np.nan
for adjustment, index in results.groupby('adjustment').groups.items():
    valid = results.loc[index, 'p_hc3'].notna()
    results.loc[results.loc[index].index[valid], 'fdr_within_adjustment'] = multipletests(results.loc[index].loc[valid, 'p_hc3'], method='fdr_bh')[1]
results.to_csv(TABLES / 'rosmap_ad_associations.tsv', sep='\t', index=False)

score_frame = pd.DataFrame(scores)
score_frame['AD'] = analysis_metadata['AD'].to_numpy()
score_frame.to_csv(TABLES / 'rosmap_gene_set_scores.tsv', sep='\t', index=False)

high_pathology_ad = (analysis_metadata['AD'] == 1) & (analysis_metadata['braaksc'] >= 4) & (analysis_metadata['ceradsc'] >= 2)
low_pathology_control = (analysis_metadata['AD'] == 0) & (analysis_metadata['braaksc'] <= 3) & (analysis_metadata['ceradsc'] <= 2)
sensitivity_mask = high_pathology_ad | low_pathology_control
sensitivity_metadata = analysis_metadata.loc[sensitivity_mask].copy()
sensitivity_expression = expression_symbols.loc[sensitivity_mask.to_numpy()]
sensitivity_rows = []
for set_name, symbols in GENE_SETS.items():
    present = [symbol for symbol in symbols if symbol in sensitivity_expression.columns]
    score = sensitivity_expression[present].mean(axis=1)
    sensitivity_rows.append(fit_score(score, set_name, '1', sensitivity_metadata))
    sensitivity_rows.append(fit_score(score, set_name, base_covariates, sensitivity_metadata))
    sensitivity_rows.append(fit_score(score, set_name, base_covariates + ' + C(apoe_genotype)', sensitivity_metadata))
pd.DataFrame(sensitivity_rows).to_csv(TABLES / 'rosmap_pathology_sensitivity.tsv', sep='\t', index=False)

summary = {
    'expression_shape': list(expression.shape),
    'matched_participants': int(metadata['projid'].notna().sum()),
    'unique_participants': int(metadata['projid'].nunique()),
    'diagnosis_counts_all_matched': {str(key): int(value) for key, value in metadata['cogdx'].value_counts(dropna=False).items()},
    'analysis_ad_n': int(analysis_metadata['AD'].sum()),
    'analysis_control_n': int(analysis_metadata['control'].sum()),
    'high_pathology_ad_n': int(high_pathology_ad.sum()),
    'low_pathology_control_n': int(low_pathology_control.sum()),
    'expression_already_residualized': True,
    'main_adjustment': base_covariates + apoe_covariates,
    'pathology_sensitivity_adjustment': base_covariates + ' + C(apoe_genotype)',
    'tdp43_labels_available': False,
    'gene_sets': GENE_SETS,
}
with open(LOGS / 'rosmap_summary.json', 'w') as handle:
    json.dump(summary, handle, indent=2)

print(json.dumps(summary, indent=2))
print(results.loc[results['adjustment'] == base_covariates + apoe_covariates, ['label', 'n', 'ad_coef', 'ci_low', 'ci_high', 'p_hc3', 'fdr_within_adjustment']].to_string(index=False))
