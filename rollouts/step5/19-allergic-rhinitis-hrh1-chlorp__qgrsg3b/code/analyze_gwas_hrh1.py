import json
from pathlib import Path

import pandas as pd


out = Path('/app/analysis')
lookup = json.loads((out / 'ensembl_hrh1_lookup.json').read_text())
start = int(lookup['start'])
end = int(lookup['end'])
chromosome = str(lookup['seq_region_name'])
region = pd.read_csv(out / 'gwas_hrh1_region.tsv', sep='\t')
region['base_pair_location'] = pd.to_numeric(region['base_pair_location'], errors='coerce')
region['p_value'] = pd.to_numeric(region['p_value'], errors='coerce')
region = region.dropna(subset=['base_pair_location', 'p_value'])

windows = [
    ('HRH1_gene', start, end),
    ('HRH1_plus_minus_100kb', start - 100000, end + 100000),
    ('HRH1_plus_minus_500kb', start - 500000, end + 500000),
    ('extract_chr3_10_to_12_5Mb', 10000000, 12500000),
]
summary_rows = []
top_rows = []
for name, window_start, window_end in windows:
    subset = region[(region.base_pair_location >= window_start) & (region.base_pair_location <= window_end)].copy()
    subset = subset.sort_values('p_value')
    n_variants = len(subset)
    bonferroni_p = 0.05 / n_variants if n_variants else float('nan')
    min_p = float(subset.p_value.min()) if n_variants else float('nan')
    summary_rows.append({
        'window': name,
        'chromosome': chromosome,
        'start': window_start,
        'end': window_end,
        'variants': n_variants,
        'min_p': min_p,
        'variants_p_lt_5e_8': int((subset.p_value < 5e-8).sum()),
        'variants_p_lt_window_bonferroni_0_05': int((subset.p_value < bonferroni_p).sum()),
        'window_bonferroni_p': bonferroni_p,
    })
    for rank, (_, row) in enumerate(subset.head(10).iterrows(), start=1):
        top_rows.append({
            'window': name,
            'rank': rank,
            'chromosome': row['chromosome'],
            'position': int(row['base_pair_location']),
            'rsid': row.get('rsid'),
            'effect_allele': row.get('effect_allele'),
            'other_allele': row.get('other_allele'),
            'beta': row.get('beta'),
            'standard_error': row.get('standard_error'),
            'effect_allele_frequency': row.get('effect_allele_frequency'),
            'p_value': row['p_value'],
            'n': row.get('n'),
        })
summary = pd.DataFrame(summary_rows)
top = pd.DataFrame(top_rows)
summary.to_csv(out / 'gwas_hrh1_window_summary.csv', index=False)
top.to_csv(out / 'gwas_hrh1_top_variants.csv', index=False)
print('HRH1', chromosome, start, end)
print(summary.to_string(index=False))
print('\nTOP VARIANTS PER WINDOW')
for name, _, _ in windows:
    print('\n' + name)
    print(top[top.window == name].head(5).to_string(index=False))
