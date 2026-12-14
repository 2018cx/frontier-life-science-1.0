import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats


ROOT = Path('/app')
OUT = ROOT / 'analysis' / 'depmap_outputs'
RNG = np.random.default_rng(20261210)


def clean_json(value):
    if isinstance(value, dict):
        return {str(key): clean_json(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean_json(item) for item in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        return None if not np.isfinite(value) else float(value)
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if pd.isna(value):
        return None
    return value


def group_summary(frame, group_column, value_column='effect_PRMT5'):
    rows = []
    for name, group in frame.groupby(group_column, dropna=False):
        values = group[value_column].dropna().astype(float)
        rows.append({
            group_column: str(name),
            'n': len(values),
            'mean': values.mean(),
            'median': values.median(),
            'sd': values.std(),
            'dependent_n_lt_minus_0.5': int((values < -0.5).sum()),
            'dependent_fraction_lt_minus_0.5': float((values < -0.5).mean()),
            'common_essential_mean': group['common_essential_mean'].mean(),
        })
    return rows


def two_group_test(first, second):
    first = np.asarray(first, dtype=float)
    second = np.asarray(second, dtype=float)
    first = first[np.isfinite(first)]
    second = second[np.isfinite(second)]
    result = {'n_first': len(first), 'n_second': len(second), 'mean_difference_first_minus_second': float(first.mean() - second.mean()) if len(first) and len(second) else None}
    if len(first) >= 2 and len(second) >= 2:
        welch = stats.ttest_ind(first, second, equal_var=False)
        mann = stats.mannwhitneyu(first, second, alternative='two-sided', method='auto')
        result.update({
            'welch_t': float(welch.statistic),
            'welch_p': float(welch.pvalue),
            'mann_whitney_U': float(mann.statistic),
            'mann_whitney_p': float(mann.pvalue),
            'cliffs_delta_first_minus_second': float(2 * mann.statistic / (len(first) * len(second)) - 1),
        })
        if len(first) >= 3 and len(second) >= 3:
            differences = []
            for _ in range(10000):
                first_sample = RNG.choice(first, size=len(first), replace=True)
                second_sample = RNG.choice(second, size=len(second), replace=True)
                differences.append(first_sample.mean() - second_sample.mean())
            result['bootstrap_95CI_mean_difference'] = [float(np.quantile(differences, 0.025)), float(np.quantile(differences, 0.975))]
    if len(first) and len(second):
        table = [[int((first < -0.5).sum()), int((first >= -0.5).sum())], [int((second < -0.5).sum()), int((second >= -0.5).sum())]]
        fisher = stats.fisher_exact(table, alternative='two-sided')
        result['dependency_threshold_table_first_rows_second_columns'] = table
        result['fisher_p_dependency_threshold'] = float(fisher.pvalue)
    return result


def robust_ols(frame, outcome, predictors):
    data = frame[[outcome] + predictors].dropna().astype(float).copy()
    used = [predictor for predictor in predictors if data[predictor].nunique() > 1]
    if len(data) <= len(used) + 2:
        return {'status': 'insufficient degrees of freedom', 'n': len(data), 'predictors': used}
    design = sm.add_constant(data[used], has_constant='add')
    if np.linalg.matrix_rank(design.to_numpy()) < design.shape[1]:
        return {'status': 'rank deficient', 'n': len(data), 'predictors': used}
    fit = sm.OLS(data[outcome], design).fit(cov_type='HC3')
    terms = {}
    for term in design.columns:
        terms[term] = {
            'coefficient': float(fit.params[term]),
            'HC3_se': float(fit.bse[term]),
            'p': float(fit.pvalues[term]),
            '95CI': [float(fit.conf_int().loc[term, 0]), float(fit.conf_int().loc[term, 1])],
        }
    return {'status': 'ok', 'n': len(data), 'r_squared': float(fit.rsquared), 'predictors': used, 'terms': terms}


def phenotype_crosstab(frame, er_column='ER_status', rb_column='RB1_def_strict'):
    return pd.crosstab(frame[er_column], frame[rb_column], dropna=False).reset_index().to_dict(orient='records')


def main():
    merged = pd.read_csv(OUT / 'breast_merged.csv', low_memory=False)
    screens = pd.read_csv(OUT / 'breast_screen_effects.csv', low_memory=False)
    invasive = merged[merged['invasive']].copy()
    analyzed = invasive[invasive['effect_PRMT5'].notna()].copy()
    curated = analyzed[analyzed['ER_status'].isin(['ER+', 'ER-'])].copy()
    strict_known = curated[curated['RB1_status_known_strict']].copy()
    strict_known['RB1_strict_binary'] = strict_known['RB1_def_strict'].astype(int)
    strict_known['MTAP_binary'] = strict_known['MTAP_loss'].astype(int)
    strict_known['ER_binary'] = strict_known['ER_pos'].astype(int)

    report = {
        'analysis_population': {
            'all_breast_models': len(merged),
            'invasive_models': len(invasive),
            'invasive_with_Prmt5_effect': len(analyzed),
            'curated_ER_with_Prmt5_effect': len(curated),
            'strict_RB1_status_known_with_curated_ER': len(strict_known),
            'excluded_non_invasive_or_non_cancerous': int((~merged['invasive']).sum()),
            'curated_ER_counts': curated['ER_status'].value_counts().to_dict(),
            'missing_RB1_CN_among_curated': int(curated['cn_RB1'].isna().sum()),
        },
        'curated_ER_x_RB1_strict': phenotype_crosstab(strict_known),
        'curated_ER_x_RB1_broad': phenotype_crosstab(curated, rb_column='RB1_def_broad'),
        'group_summaries_strict': group_summary(strict_known.assign(group=strict_known['ER_status'] + '/RB1' + strict_known['RB1_def_strict'].map({True: 'def', False: 'WT'})), 'group'),
    }

    definitions = ['RB1_def_strict', 'RB1_def_broad', 'RB1_def_cnonly', 'RB1_def_mutonly']
    definition_results = {}
    for definition in definitions:
        if definition == 'RB1_def_strict':
            known = curated[curated['RB1_status_known_strict']].copy()
        else:
            known = curated[curated['cn_RB1'].notna() | curated['RB1_lof_n'].gt(0)].copy()
        known['RB1_binary'] = known[definition].astype(int)
        er_negative = known[known['ER_status'].eq('ER-')].copy()
        er_positive = known[known['ER_status'].eq('ER+')].copy()
        first = er_negative.loc[er_negative['RB1_binary'].eq(1), 'effect_PRMT5']
        second = er_negative.loc[er_negative['RB1_binary'].eq(0), 'effect_PRMT5']
        definition_results[definition] = {
            'ER_status_counts': known.groupby(['ER_status', definition]).size().rename('n').reset_index().to_dict(orient='records'),
            'ER_positive_RB1_def_n': int(er_positive[definition].sum()),
            'ER_negative_RB1_comparison': two_group_test(first, second),
            'ER_negative_adjusted_OLS': robust_ols(er_negative, 'effect_PRMT5', ['RB1_binary', 'MTAP_loss', 'common_essential_mean', 'cn_PRMT5']),
        }
    report['RB1_definitions'] = definition_results

    report['joint_ER_RB_interaction'] = {
        'status': 'not identifiable',
        'reason': 'No curated ER+ invasive line meets the stringent RB1-deficiency definition (homozygous loss or biallelic LoF evidence), so the ER+ RB1-def versus ER+ RB1-WT contrast has zero observations.',
        'required_observation': 'PRMT5 CRISPR dependency measurements in multiple ER+ RB1-deficient models, with matched ER+ RB1-intact controls and ER- RB1-deficient/intact controls.',
    }

    mtap_known = strict_known[strict_known['cn_MTAP'].notna()].copy()
    mtap_known['MTAP_binary'] = mtap_known['MTAP_loss'].astype(int)
    report['MTAP_positive_control'] = {
        'group_summaries': group_summary(mtap_known.assign(group=mtap_known['MTAP_loss'].map({True: 'MTAP_loss', False: 'MTAP_intact'})), 'group'),
        'all_curated_ER_test': two_group_test(mtap_known.loc[mtap_known['MTAP_binary'].eq(1), 'effect_PRMT5'], mtap_known.loc[mtap_known['MTAP_binary'].eq(0), 'effect_PRMT5']),
        'adjusted_OLS': robust_ols(mtap_known, 'effect_PRMT5', ['MTAP_binary', 'ER_binary', 'common_essential_mean', 'cn_PRMT5']),
        'ER_positive_test': two_group_test(mtap_known.loc[mtap_known['ER_status'].eq('ER+') & mtap_known['MTAP_binary'].eq(1), 'effect_PRMT5'], mtap_known.loc[mtap_known['ER_status'].eq('ER+') & mtap_known['MTAP_binary'].eq(0), 'effect_PRMT5']),
        'ER_negative_test': two_group_test(mtap_known.loc[mtap_known['ER_status'].eq('ER-') & mtap_known['MTAP_binary'].eq(1), 'effect_PRMT5'], mtap_known.loc[mtap_known['ER_status'].eq('ER-') & mtap_known['MTAP_binary'].eq(0), 'effect_PRMT5']),
    }

    er_negative = strict_known[strict_known['ER_status'].eq('ER-')].copy()
    er_negative['RB1_MTAP_group'] = er_negative['RB1_def_strict'].map({True: 'RB1_def', False: 'RB1_WT'}) + '/' + er_negative['MTAP_loss'].map({True: 'MTAP_loss', False: 'MTAP_intact'})
    report['ER_negative_RB1_MTAP_strata'] = group_summary(er_negative, 'RB1_MTAP_group')

    screen_results = {}
    for library, screen_frame in screens.groupby('Library'):
        joined = screen_frame.merge(strict_known[['ModelID', 'ER_status', 'RB1_def_strict', 'MTAP_loss', 'common_essential_mean']], on='ModelID', how='inner')
        joined = joined[joined['PRMT5'].notna()].copy()
        library_result = {'n_screens': len(joined), 'n_models': joined['ModelID'].nunique()}
        for phenotype in ['RB1_def_strict', 'MTAP_loss']:
            positive = joined.loc[joined[phenotype].eq(True), 'PRMT5']
            negative = joined.loc[joined[phenotype].eq(False), 'PRMT5']
            library_result[phenotype] = two_group_test(positive, negative)
            er_neg = joined[joined['ER_status'].eq('ER-')]
            if phenotype == 'RB1_def_strict':
                library_result['RB1_def_strict_ER_negative'] = two_group_test(er_neg.loc[er_neg[phenotype].eq(True), 'PRMT5'], er_neg.loc[er_neg[phenotype].eq(False), 'PRMT5'])
        screen_results[library] = library_result
    report['screen_library_replication'] = screen_results

    er_positive = strict_known[strict_known['ER_status'].eq('ER+')].copy()
    er_positive['E2F_expression_score'] = er_positive[['expr_E2F1', 'expr_MCM2', 'expr_PCNA', 'expr_CCNE1', 'expr_CDC20']].mean(axis=1)
    er_positive['CDKN2A_loss'] = er_positive['cn_CDKN2A'].le(1.0)
    report['ER_positive_exploratory_proxies'] = {
        'n': len(er_positive),
        'RB1_expression_spearman_with_PRMT5_effect': float(stats.spearmanr(er_positive['expr_RB1'], er_positive['effect_PRMT5'], nan_policy='omit').statistic),
        'E2F_expression_spearman_with_PRMT5_effect': float(stats.spearmanr(er_positive['E2F_expression_score'], er_positive['effect_PRMT5'], nan_policy='omit').statistic),
        'CDKN2A_loss_n': int(er_positive['CDKN2A_loss'].sum()),
        'CDKN2A_loss_also_MTAP_loss_n': int((er_positive['CDKN2A_loss'] & er_positive['MTAP_loss']).sum()),
        'CDKN2A_loss_vs_intact_test': two_group_test(er_positive.loc[er_positive['CDKN2A_loss'], 'effect_PRMT5'], er_positive.loc[~er_positive['CDKN2A_loss'], 'effect_PRMT5']),
        'note': 'CDKN2A loss is an RB-pathway proxy, not evidence of RB1 protein deficiency; all observed ER+ CDKN2A-loss cases also have MTAP loss.',
    }

    expression_known = analyzed[analyzed['cn_RB1'].notna() | analyzed['RB1_lof_n'].gt(0)].copy()
    report['expression_imputed_ER_sensitivity'] = {
        'ER_RB1_strict_counts': phenotype_crosstab(expression_known, er_column='ER_status_expression', rb_column='RB1_def_strict'),
        'group_summaries': group_summary(expression_known.assign(group=expression_known['ER_status_expression'] + '/RB1' + expression_known['RB1_def_strict'].map({True: 'def', False: 'WT'})), 'group'),
    }

    er_validation = curated.dropna(subset=['ESR1_log2tpm1', 'PGR_log2tpm1']).copy()
    positive_values = er_validation.loc[er_validation['ER_status'].eq('ER+'), 'ESR1_log2tpm1'].to_numpy()
    negative_values = er_validation.loc[er_validation['ER_status'].eq('ER-'), 'ESR1_log2tpm1'].to_numpy()
    ranks = stats.rankdata(np.concatenate([positive_values, negative_values]))
    auc = (ranks[:len(positive_values)].sum() - len(positive_values) * (len(positive_values) + 1) / 2) / (len(positive_values) * len(negative_values))
    report['ER_label_validation'] = {
        'n': len(er_validation),
        'ESR1_AUC_curated_ER': float(auc),
        'ESR1_mann_whitney_p': float(stats.mannwhitneyu(positive_values, negative_values, alternative='two-sided').pvalue),
        'PGR_mann_whitney_p': float(stats.mannwhitneyu(er_validation.loc[er_validation['ER_status'].eq('ER+'), 'PGR_log2tpm1'], er_validation.loc[er_validation['ER_status'].eq('ER-'), 'PGR_log2tpm1'], alternative='two-sided').pvalue),
    }

    (OUT / 'analysis_results.json').write_text(json.dumps(clean_json(report), indent=2) + '\n')
    strict_known.to_csv(OUT / 'primary_analysis_models.csv', index=False)
    print(json.dumps(clean_json(report), indent=2))


if __name__ == '__main__':
    main()
