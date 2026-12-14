import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
import statsmodels.api as sm
from scipy.special import logsumexp
from scipy.stats import chi2, norm

REGION = Path('/app/analysis/gwas_regions')
OUT = Path('/app/analysis')
IL4R_START = 27313462
IL4R_END = 27365558
CIS_START = IL4R_START - 1000000
CIS_END = IL4R_END + 1000000
SHIFT_GRCH37_TO_GRCH38 = 11321
COMPLEMENT = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}
AMBIGUOUS = {frozenset(('A', 'T')), frozenset(('C', 'G'))}


def bh(pvalues):
    p = np.asarray(pvalues, dtype=float)
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    result = np.empty_like(ranked)
    result[order] = np.minimum(ranked, 1.0)
    return result


def allele_key(position, allele_a, allele_b):
    return position, *sorted((allele_a, allele_b))


def load_summary(source_id):
    frame = pd.read_csv(REGION / f'{source_id}.region.tsv', sep='\t')
    frame['source_id'] = source_id
    frame['pos38'] = frame['base_pair_location'].astype(int)
    frame['pos37'] = frame['pos38'] + SHIFT_GRCH37_TO_GRCH38
    frame['rsid'] = frame['rs_id'].fillna(frame['rsid']) if 'rs_id' in frame.columns else frame['rsid']
    frame['rsid'] = frame['rsid'].fillna('').astype(str)
    frame['eaf'] = frame['effect_allele_frequency'].astype(float)
    if 'odds_ratio' in frame.columns:
        frame['beta'] = np.log(frame['odds_ratio'].astype(float))
        ci_width = np.log(frame['ci_upper'].astype(float)) - np.log(frame['ci_lower'].astype(float))
        frame['se'] = ci_width / (2 * 1.959963984540054)
        if frame['standard_error'].notna().any():
            frame['se'] = frame['standard_error'].fillna(frame['se'])
    else:
        frame['beta'] = frame['beta'].astype(float)
        frame['se'] = frame['standard_error'].astype(float)
    frame['is_snp'] = (frame['effect_allele'].str.len() == 1) & (frame['other_allele'].str.len() == 1)
    frame['is_common'] = (frame['eaf'] >= 0.01) & (frame['eaf'] <= 0.99)
    frame['is_nonpalindromic'] = ~frame.apply(lambda row: frozenset((row.effect_allele, row.other_allele)) in AMBIGUOUS, axis=1)
    frame['key'] = [allele_key(int(pos), str(a), str(b)) for pos, a, b in zip(frame.pos37, frame.effect_allele, frame.other_allele)]
    frame = frame[(frame.pos38 >= CIS_START) & (frame.pos38 <= CIS_END)].copy()
    return frame


def load_1000g_eur():
    panel = pd.read_csv('/app/data/1000G.panel', sep='\t')
    eur_samples = set(panel.loc[panel.super_pop == 'EUR', 'sample'])
    vcf = pysam.VariantFile('/app/data/1000G_chr16_region.vcf')
    samples = list(vcf.header.samples)
    eur_indices = [i for i, sample in enumerate(samples) if sample in eur_samples]
    variants = []
    dosage_rows = []
    for record in vcf:
        if record.pos < CIS_START + SHIFT_GRCH37_TO_GRCH38 or record.pos > CIS_END + SHIFT_GRCH37_TO_GRCH38:
            continue
        if len(record.ref) != 1 or record.alts is None or len(record.alts) != 1 or len(record.alts[0]) != 1:
            continue
        if record.ref not in 'ACGT' or record.alts[0] not in 'ACGT':
            continue
        genotypes = [record.samples[i] for i in eur_indices]
        dosage = np.asarray([sum(allele for allele in gt.allele_indices if allele is not None)
                             if not any(allele is None for allele in gt.allele_indices) else np.nan
                             for gt in genotypes], dtype=np.float32)
        mean_dosage = np.nanmean(dosage)
        dosage = np.where(np.isnan(dosage), mean_dosage, dosage)
        maf = min(mean_dosage / 2, 1 - mean_dosage / 2)
        if maf < 0.01:
            continue
        pos38 = record.pos - SHIFT_GRCH37_TO_GRCH38
        key = allele_key(record.pos, record.ref, record.alts[0])
        variants.append({'key': key, 'pos38': pos38, 'ref': record.ref, 'alt': record.alts[0],
                         'rsid': record.id, 'maf': maf})
        dosage_rows.append(dosage)
    matrix = np.vstack(dosage_rows)
    key_to_index = {variant['key']: i for i, variant in enumerate(variants)}
    return variants, matrix, key_to_index, len(eur_indices)


def find_vcf_index(row, key_to_index):
    key = row['key']
    if key in key_to_index:
        return key_to_index[key]
    position, allele_a, allele_b = key
    complement_key = allele_key(position, COMPLEMENT.get(allele_a, allele_a), COMPLEMENT.get(allele_b, allele_b))
    return key_to_index.get(complement_key)


def r_squared(index_a, index_b, dosage_matrix):
    if index_a == index_b:
        return 1.0
    a = dosage_matrix[index_a].astype(float)
    b = dosage_matrix[index_b].astype(float)
    a = a - a.mean()
    b = b - b.mean()
    denominator = math.sqrt(float(a @ a) * float(b @ b))
    return float((a @ b / denominator) ** 2) if denominator > 0 else 0.0


def clump(frame, dosage_matrix, key_to_index, r2_threshold=0.1, prioritize=None, max_variants=None):
    frame = frame.copy()
    if prioritize is None:
        prioritize = frame['p_value']
    frame['priority'] = prioritize
    frame = frame.sort_values(['priority', 'p_value', 'pos38'])
    selected = []
    selected_indices = []
    for _, row in frame.iterrows():
        if max_variants is not None and len(selected) >= max_variants:
            break
        index = find_vcf_index(row, key_to_index)
        if index is None:
            continue
        if any(r_squared(index, selected_index, dosage_matrix) >= r2_threshold for selected_index in selected_indices):
            continue
        selected.append(row)
        selected_indices.append(index)
    return pd.DataFrame(selected)


def harmonize(exposure, outcome):
    merged = exposure.merge(outcome, on='key', how='inner', suffixes=('_exp', '_out'))
    if merged.empty:
        return merged
    merged = merged.sort_values('p_value_out').drop_duplicates('key')
    same = (merged.effect_allele_exp == merged.effect_allele_out) & (merged.other_allele_exp == merged.other_allele_out)
    swapped = (merged.effect_allele_exp == merged.other_allele_out) & (merged.other_allele_exp == merged.effect_allele_out)
    merged = merged[same | swapped].copy()
    merged['beta_out_harmonized'] = merged['beta_out'] * np.where(swapped.loc[merged.index], -1.0, 1.0)
    merged['se_out_harmonized'] = merged['se_out']
    merged = merged[np.isfinite(merged.beta_out_harmonized) & np.isfinite(merged.se_out_harmonized) & (merged.se_out_harmonized > 0)]
    return merged


def mr_ivw(frame):
    ratios = frame.beta_out_harmonized / frame.beta_exp
    variances = (frame.se_out_harmonized / frame.beta_exp.abs()) ** 2
    variances += (frame.beta_out_harmonized * frame.se_exp / frame.beta_exp ** 2) ** 2
    frame = frame.copy()
    frame['ratio'] = ratios
    frame['ratio_se'] = np.sqrt(variances)
    frame['ratio_p'] = 2 * norm.sf(np.abs(ratios / frame.ratio_se))
    frame['f_statistic'] = (frame.beta_exp / frame.se_exp) ** 2
    weights = 1 / frame.ratio_se ** 2
    beta_fixed = float(np.sum(weights * ratios) / np.sum(weights))
    se_fixed = float(np.sqrt(1 / np.sum(weights)))
    q = float(np.sum(weights * (ratios - beta_fixed) ** 2))
    df = len(frame) - 1
    q_p = float(chi2.sf(q, df)) if df > 0 else np.nan
    tau2 = max(0.0, (q - df) / (np.sum(weights) - np.sum(weights ** 2) / np.sum(weights))) if df > 0 else 0.0
    random_weights = 1 / (frame.ratio_se ** 2 + tau2)
    beta_random = float(np.sum(random_weights * ratios) / np.sum(random_weights))
    se_random = float(np.sqrt(1 / np.sum(random_weights)))
    summary = {
        'n_instruments': len(frame),
        'beta_ivw_fixed': beta_fixed,
        'se_ivw_fixed': se_fixed,
        'p_ivw_fixed': float(2 * norm.sf(abs(beta_fixed / se_fixed))),
        'or_per_exposure_unit': float(np.exp(beta_fixed)),
        'beta_ivw_random': beta_random,
        'se_ivw_random': se_random,
        'p_ivw_random': float(2 * norm.sf(abs(beta_random / se_random))),
        'cochran_q': q,
        'cochran_q_df': df,
        'cochran_q_p': q_p,
        'i_squared': float(max(0.0, (q - df) / q)) if q > 0 else 0.0,
        'tau_squared': float(tau2),
        'min_instrument_f': float(frame.f_statistic.min()),
        'max_abs_ratio_p': float(frame.ratio_p.max()),
    }
    if len(frame) >= 3:
        x = frame.beta_exp.to_numpy()
        y = frame.beta_out_harmonized.to_numpy()
        w = 1 / frame.se_out_harmonized.to_numpy() ** 2
        model = sm.WLS(y, sm.add_constant(x), weights=w).fit()
        summary['mr_egger_slope'] = float(model.params[1])
        summary['mr_egger_slope_se'] = float(model.bse[1])
        summary['mr_egger_slope_p'] = float(model.pvalues[1])
        summary['mr_egger_intercept'] = float(model.params[0])
        summary['mr_egger_intercept_se'] = float(model.bse[0])
        summary['mr_egger_intercept_p'] = float(model.pvalues[0])
        ratios_array = np.asarray(ratios, dtype=float)
        weights_array = np.asarray(weights, dtype=float)
        order = np.argsort(ratios_array)
        cumulative = np.cumsum(weights_array[order])
        median_index = order[np.searchsorted(cumulative, cumulative[-1] / 2)]
        summary['weighted_median_beta'] = float(ratios_array[median_index])
    return frame, summary


def log_bayes_factor(z, prior_sd=1.0):
    variance = prior_sd ** 2
    return 0.5 * math.log(variance / (1 + variance)) + 0.5 * np.asarray(z) ** 2 * variance / (1 + variance)


def coloc_single_signal(exposure_frame, outcome_frame, prior_p1=1e-4, prior_p2=1e-4, prior_p12=1e-5, prior_sd=1.0):
    merged = exposure_frame.merge(outcome_frame, on='key', how='inner', suffixes=('_exp', '_out'))
    merged = merged[np.isfinite(merged.beta_exp) & np.isfinite(merged.se_exp) &
                    np.isfinite(merged.beta_out_harmonized) & np.isfinite(merged.se_out_harmonized)].copy()
    if merged.empty:
        return {'n_sentinels': 0}
    merged['z_exp'] = merged.beta_exp / merged.se_exp
    merged['z_out'] = merged.beta_out_harmonized / merged.se_out_harmonized
    logbf_exp = log_bayes_factor(merged.z_exp, prior_sd)
    logbf_out = log_bayes_factor(merged.z_out, prior_sd)
    log_h0 = 0.0
    log_h1 = logsumexp(logbf_exp)
    log_h2 = logsumexp(logbf_out)
    log_h4 = float(np.sum(logbf_exp + logbf_out))
    log_h3 = float(logsumexp(logbf_exp) + logsumexp(logbf_out) - log_h4)
    priors = np.array([1 - prior_p1 - prior_p2 + prior_p12,
                       prior_p1 - prior_p12, prior_p2 - prior_p12, prior_p12, prior_p12], dtype=float)
    log_likelihoods = np.array([log_h0, log_h1, log_h2, log_h3, log_h4])
    log_posterior = log_likelihoods + np.log(priors)
    posterior = np.exp(log_posterior - logsumexp(log_posterior))
    result = {
        'n_sentinels': len(merged),
        'PP0': float(posterior[0]), 'PP1': float(posterior[1]), 'PP2': float(posterior[2]),
        'PP3': float(posterior[3]), 'PP4': float(posterior[4]),
        'prior_p12': prior_p12, 'prior_sd_on_z': prior_sd,
        'top_exposure_rsid': str(merged.loc[merged.z_exp.abs().idxmax(), 'rsid_exp']),
        'top_outcome_rsid': str(merged.loc[merged.z_out.abs().idxmax(), 'rsid_out']),
    }
    return result


def main():
    summaries = {
        'GCST90469598': load_summary('GCST90469598'),
        'GCST90179336': load_summary('GCST90179336'),
        'GCST90652530': load_summary('GCST90652530'),
        'GCST90476024': load_summary('GCST90476024'),
    }
    qc = {source: {'n_rows_in_cis_window': len(frame),
                   'n_snp_common_nonpalindromic': int((frame.is_snp & frame.is_common & frame.is_nonpalindromic).sum()),
                   'n_p_lt_5e8': int((frame.p_value < 5e-8).sum()),
                   'min_p': float(frame.p_value.min())}
          for source, frame in summaries.items()}
    variants, dosage_matrix, key_to_index, n_eur = load_1000g_eur()
    qc['1000G'] = {'n_EUR_samples': n_eur, 'n_common_biallelic_SNPs_in_cis_window': len(variants)}

    instruments = {}
    instrument_rows = []
    for source in ['GCST90469598', 'GCST90179336']:
        frame = summaries[source]
        candidates = frame[frame.is_snp & frame.is_common & frame.is_nonpalindromic & (frame.p_value < 5e-8)].copy()
        selected = clump(candidates, dosage_matrix, key_to_index, r2_threshold=0.1)
        instruments[source] = selected
        for _, row in selected.iterrows():
            instrument_rows.append({'exposure': source, 'rsid': row.rsid, 'pos38': row.pos38,
                                    'effect_allele': row.effect_allele, 'other_allele': row.other_allele,
                                    'beta': row.beta, 'se': row.se, 'p_value': row.p_value,
                                    'eaf': row.eaf, 'f_statistic': (row.beta / row.se) ** 2})
    pd.DataFrame(instrument_rows).to_csv(OUT / 'mr_instruments.tsv', sep='\t', index=False)

    ukb = summaries['GCST90469598']
    greek = summaries['GCST90179336']
    replication = ukb.merge(greek, on='rsid', suffixes=('_ukb', '_greek'))
    replication = replication[(replication.effect_allele_ukb == replication.effect_allele_greek) &
                              (replication.other_allele_ukb == replication.other_allele_greek)]
    significant_both = replication[(replication.p_value_ukb < 1e-5) & (replication.p_value_greek < 1e-5)]
    replication_summary = {
        'n_shared_rsids_same_alleles': len(replication),
        'n_p_lt_1e5_in_both': len(significant_both),
        'beta_correlation_p_lt_1e5_both': float(significant_both.beta_ukb.corr(significant_both.beta_greek)),
        'sign_concordance_p_lt_1e5_both': float(np.mean(np.sign(significant_both.beta_ukb) == np.sign(significant_both.beta_greek))),
        'median_abs_beta_difference_p_lt_1e5_both': float(np.median(np.abs(significant_both.beta_ukb - significant_both.beta_greek))),
    }
    significant_both[['rsid', 'pos38_ukb', 'effect_allele_ukb', 'beta_ukb', 'se_ukb', 'p_value_ukb',
                      'beta_greek', 'se_greek', 'p_value_greek']].to_csv(OUT / 'pqtl_replication.tsv', sep='\t', index=False)

    meta_exposure = None
    if len(instruments['GCST90469598']) and len(instruments['GCST90179336']):
        exposure_union = pd.concat([instruments['GCST90469598'], instruments['GCST90179336']]).drop_duplicates('key')
        rows = []
        for _, exposure_row in exposure_union.iterrows():
            pair = summaries['GCST90469598'].merge(summaries['GCST90179336'], on='key', suffixes=('_ukb', '_greek'))
            pair = pair[pair.key == exposure_row.key]
            if len(pair) != 1:
                continue
            pair = pair.iloc[0]
            if not ((pair.effect_allele_ukb == pair.effect_allele_greek) and (pair.other_allele_ukb == pair.other_allele_greek)):
                continue
            beta_ukb, se_ukb = pair.beta_ukb, pair.se_ukb
            beta_greek, se_greek = pair.beta_greek, pair.se_greek
            weight_ukb, weight_greek = 1 / se_ukb ** 2, 1 / se_greek ** 2
            beta_meta = (weight_ukb * beta_ukb + weight_greek * beta_greek) / (weight_ukb + weight_greek)
            se_meta = math.sqrt(1 / (weight_ukb + weight_greek))
            q = weight_ukb * (beta_ukb - beta_meta) ** 2 + weight_greek * (beta_greek - beta_meta) ** 2
            rows.append({'key': pair.key, 'rsid': pair.rsid_ukb, 'pos38': pair.pos38_ukb,
                         'effect_allele': pair.effect_allele_ukb, 'other_allele': pair.other_allele_ukb,
                         'beta': beta_meta, 'se': se_meta, 'p_value': float(2 * norm.sf(abs(beta_meta / se_meta))),
                         'eaf': pair.eaf_ukb, 'beta_ukb': beta_ukb, 'se_ukb': se_ukb,
                         'beta_greek': beta_greek, 'se_greek': se_greek, 'heterogeneity_q': q})
        meta_exposure = pd.DataFrame(rows)
        instruments['meta_ukb_greek'] = meta_exposure
        meta_exposure.to_csv(OUT / 'meta_pqtl_instruments.tsv', sep='\t', index=False)

    comparisons = [
        ('GCST90469598', 'GCST90476024', 'primary_disjoint'),
        ('GCST90179336', 'GCST90652530', 'primary_disjoint'),
        ('GCST90469598', 'GCST90652530', 'sensitivity_overlap_UKB'),
        ('GCST90179336', 'GCST90476024', 'replication_disjoint'),
    ]
    if meta_exposure is not None:
        comparisons.extend([('meta_ukb_greek', 'GCST90476024', 'meta_exposure'),
                            ('meta_ukb_greek', 'GCST90652530', 'meta_exposure')])
    pairwise_rows = []
    ivw_rows = []
    sensitivity_rows = []
    coloc_rows = []
    harmonized_frames = {}
    for exposure_id, outcome_id, role in comparisons:
        exposure = instruments[exposure_id]
        outcome = summaries[outcome_id]
        merged = harmonize(exposure, outcome)
        if merged.empty:
            ivw_rows.append({'exposure': exposure_id, 'outcome': outcome_id, 'role': role, 'n_instruments': 0})
            continue
        mr_frame, mr_summary = mr_ivw(merged)
        mr_summary.update({'exposure': exposure_id, 'outcome': outcome_id, 'role': role})
        ivw_rows.append(mr_summary)
        harmonized_frames[(exposure_id, outcome_id)] = mr_frame
        for _, row in mr_frame.iterrows():
            pairwise_rows.append({'exposure': exposure_id, 'outcome': outcome_id, 'role': role,
                                  'rsid': row.rsid_exp, 'pos38': row.pos38_exp,
                                  'effect_allele': row.effect_allele_exp,
                                  'beta_exposure': row.beta_exp, 'se_exposure': row.se_exp, 'p_exposure': row.p_value_exp,
                                  'f_exposure': row.f_statistic,
                                  'beta_outcome': row.beta_out_harmonized, 'se_outcome': row.se_out_harmonized,
                                  'p_outcome_unselected': row.p_value_out,
                                  'wald_ratio': row.ratio, 'wald_se': row.ratio_se, 'wald_p': row.ratio_p})
        if len(mr_frame) >= 2:
            for index in range(len(mr_frame)):
                leave_one_out, loo_summary = mr_ivw(mr_frame.drop(mr_frame.index[index]))
                loo_summary.update({'exposure': exposure_id, 'outcome': outcome_id,
                                    'omitted_rsid': mr_frame.iloc[index].rsid_exp})
                sensitivity_rows.append(loo_summary)

        sentinel_candidates = pd.concat([
            exposure.assign(priority=exposure.p_value),
            outcome.assign(priority=outcome.p_value)
        ])
        sentinel_candidates = sentinel_candidates[sentinel_candidates.is_snp & sentinel_candidates.is_common &
                                                  sentinel_candidates.is_nonpalindromic & (sentinel_candidates.p_value < 0.01)]
        sentinels = clump(sentinel_candidates, dosage_matrix, key_to_index, r2_threshold=0.2,
                          prioritize='priority', max_variants=200)
        sentinel_keys = set(sentinels.key)
        exposure_sentinels = exposure[exposure.key.isin(sentinel_keys)]
        outcome_sentinels = outcome[outcome.key.isin(sentinel_keys)]
        outcome_sentinels = harmonize(exposure_sentinels, outcome_sentinels)
        for prior_p12 in [1e-6, 1e-5, 1e-4]:
            for prior_sd in [0.5, 1.0, 2.0]:
                result = coloc_single_signal(exposure_sentinels, outcome_sentinels,
                                             prior_p12=prior_p12, prior_sd=prior_sd)
                result.update({'exposure': exposure_id, 'outcome': outcome_id, 'role': role})
                coloc_rows.append(result)

    pairwise = pd.DataFrame(pairwise_rows)
    ivw = pd.DataFrame(ivw_rows)
    if 'p_ivw_fixed' in ivw:
        ivw['q_ivw_fixed_across_primary_and_meta'] = bh(ivw.p_ivw_fixed.fillna(1.0))
    pairwise.to_csv(OUT / 'mr_pairwise.tsv', sep='\t', index=False)
    ivw.to_csv(OUT / 'mr_ivw.tsv', sep='\t', index=False)
    pd.DataFrame(sensitivity_rows).to_csv(OUT / 'mr_leave_one_out.tsv', sep='\t', index=False)
    pd.DataFrame(coloc_rows).to_csv(OUT / 'coloc_sensitivity.tsv', sep='\t', index=False)

    ld_rows = []
    for exposure_id in ['GCST90469598', 'GCST90179336']:
        for outcome_id in ['GCST90652530', 'GCST90476024']:
            exposure = instruments[exposure_id]
            outcome = summaries[outcome_id]
            outcome_lead = outcome.nsmallest(1, 'p_value').iloc[0]
            for _, row in exposure.iterrows():
                index_exp = find_vcf_index(row, key_to_index)
                index_out = find_vcf_index(outcome_lead, key_to_index)
                ld_rows.append({'exposure': exposure_id, 'outcome': outcome_id,
                                'exposure_rsid': row.rsid, 'exposure_pos38': row.pos38,
                                'outcome_lead_rsid': outcome_lead.rsid, 'outcome_lead_pos38': outcome_lead.pos38,
                                'distance_bp': abs(int(row.pos38) - int(outcome_lead.pos38)),
                                'r2_EUR_1000G': r_squared(index_exp, index_out, dosage_matrix) if index_exp is not None and index_out is not None else np.nan})
    pd.DataFrame(ld_rows).to_csv(OUT / 'ld_lead_pairs.tsv', sep='\t', index=False)

    results = {'qc': qc, 'pqtl_replication': replication_summary,
               'instruments': pd.DataFrame(instrument_rows).to_dict('records'),
               'mr_ivw': ivw.replace({np.nan: None}).to_dict('records'),
               'ld_lead_pairs': pd.DataFrame(ld_rows).replace({np.nan: None}).to_dict('records'),
               'coloc_default': [row for row in coloc_rows if row['prior_p12'] == 1e-5 and row['prior_sd_on_z'] == 1.0]}
    json.dump(results, open(OUT / 'genetics_results.json', 'w'), indent=2,
              default=lambda value: value.item() if hasattr(value, 'item') else str(value))
    print(json.dumps({'qc': qc, 'pqtl_replication': replication_summary,
                      'instruments': pd.DataFrame(instrument_rows).to_dict('records'),
                      'mr_ivw': ivw.to_dict('records'), 'ld_lead_pairs': pd.DataFrame(ld_rows).to_dict('records'),
                      'coloc_default': results['coloc_default']}, indent=2, default=str))


if __name__ == '__main__':
    main()
