import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2, norm

ROOT = Path('/app/analysis')


def load_finn_gen():
    data = pd.read_csv(ROOT / 'finn_gen_r11_psoriasis_variant.txt', sep='\t').iloc[0]
    return {
        'dataset': 'FinnGen_R11',
        'cohort': 'FinnGen',
        'genome_build': 'GRCh38',
        'chromosome': int(data['#chrom']),
        'position': int(data.pos),
        'effect_allele': data.alt,
        'other_allele': data.ref,
        'beta': float(data.beta),
        'se': float(data.sebeta),
        'p_value': float(data.pval),
        'effect_allele_frequency': float(data.af_alt),
        'independent_of_finn_gen': True,
    }


def load_gwas_catalog(accession, dataset_name, cohort, position, independent_of_finn_gen):
    data = pd.read_csv(ROOT / f'{accession}_rs34536443.tsv', sep='\t')
    if 'rsid' in data.columns:
        selected = data[data.rsid.fillna('') == 'rs34536443']
    else:
        selected = data[(data.chromosome.astype(int) == 19) & (data.base_pair_location.astype(int) == position)]
    selected = selected[selected.effect_allele.str.upper().isin(['G', 'C']) & selected.other_allele.str.upper().isin(['G', 'C'])]
    if len(selected) != 1:
        raise RuntimeError(f'{accession}: expected one G/C row, found {len(selected)}')
    row = selected.iloc[0]
    return {
        'dataset': dataset_name,
        'cohort': cohort,
        'genome_build': 'GRCh37',
        'chromosome': int(row.chromosome),
        'position': int(row.base_pair_location),
        'effect_allele': row.effect_allele.upper(),
        'other_allele': row.other_allele.upper(),
        'beta': float(row.beta),
        'se': float(row.standard_error),
        'p_value': float(row.p_value),
        'effect_allele_frequency': float(row.effect_allele_frequency) if 'effect_allele_frequency' in row and pd.notna(row.effect_allele_frequency) else np.nan,
        'independent_of_finn_gen': independent_of_finn_gen,
    }


def harmonize(rows):
    output = []
    for row in rows:
        row = row.copy()
        if row['effect_allele'] == 'C' and row['other_allele'] == 'G':
            pass
        elif row['effect_allele'] == 'G' and row['other_allele'] == 'C':
            row['beta'] = -row['beta']
            row['effect_allele'] = 'C'
            row['other_allele'] = 'G'
        else:
            raise RuntimeError(f"Unexpected alleles: {row['effect_allele']}/{row['other_allele']}")
        row['OR_C_vs_G'] = float(np.exp(row['beta']))
        row['CI_low'] = float(np.exp(row['beta'] - 1.96 * row['se']))
        row['CI_high'] = float(np.exp(row['beta'] + 1.96 * row['se']))
        row['Wald_p'] = float(2 * norm.sf(abs(row['beta'] / row['se'])))
        output.append(row)
    return pd.DataFrame(output)


def meta_analysis(data):
    weights = 1 / data.se ** 2
    pooled_beta = float(np.sum(weights * data.beta) / np.sum(weights))
    pooled_se = float(np.sqrt(1 / np.sum(weights)))
    q = float(np.sum(weights * (data.beta - pooled_beta) ** 2))
    degrees = len(data) - 1
    return {
        'datasets': ';'.join(data.dataset),
        'k': len(data),
        'pooled_beta_C_vs_G': pooled_beta,
        'pooled_se': pooled_se,
        'pooled_OR_C_vs_G': float(np.exp(pooled_beta)),
        'pooled_CI_low': float(np.exp(pooled_beta - 1.96 * pooled_se)),
        'pooled_CI_high': float(np.exp(pooled_beta + 1.96 * pooled_se)),
        'pooled_p': float(2 * norm.sf(abs(pooled_beta / pooled_se))),
        'Cochran_Q': q,
        'Q_df': degrees,
        'Q_p': float(chi2.sf(q, degrees)) if degrees else np.nan,
        'I2_percent': float(max(0, (q - degrees) / q) * 100) if q > 0 else 0.0,
    }


def main():
    rows = [
        load_finn_gen(),
        load_gwas_catalog('GCST90984667', 'GCST90984667_UKB', 'UKB', 10463118, True),
        load_gwas_catalog('GCST90472771', 'GCST90472771_multi', '18-study meta-analysis including UKB', 10463118, True),
    ]
    data = harmonize(rows)
    data.to_csv(ROOT / 'gwas_variant_results.tsv', sep='\t', index=False)
    print(data.to_string(index=False))
    independent = data[data.dataset.isin(['FinnGen_R11', 'GCST90984667_UKB'])]
    primary = meta_analysis(independent)
    sensitivity = meta_analysis(data)
    reported_z = np.sign(independent.beta.to_numpy()) * norm.isf(independent.p_value.to_numpy() / 2)
    primary['reported_p_Fisher_combined'] = float(chi2.sf(-2 * np.sum(np.log(independent.p_value)), 2 * len(independent)))
    primary['reported_p_Stouffer_z'] = float(np.sum(reported_z) / np.sqrt(len(reported_z)))
    primary['reported_p_Stouffer_combined'] = float(2 * norm.sf(abs(primary['reported_p_Stouffer_z'])))
    primary['per_dataset_reported_p_z'] = dict(zip(independent.dataset, reported_z.tolist()))
    (ROOT / 'gwas_meta_two_independent.json').write_text(json.dumps(primary, indent=2) + '\n')
    (ROOT / 'gwas_meta_with_overlapping_multicohort.json').write_text(json.dumps(sensitivity, indent=2) + '\n')
    print('\nPrimary meta-analysis (FinnGen + UKB only):')
    print(json.dumps(primary, indent=2))
    print('\nSensitivity meta-analysis including overlapping multi-cohort dataset (not independent):')
    print(json.dumps(sensitivity, indent=2))


if __name__ == '__main__':
    main()
