import numpy as np
import pandas as pd

from common import GENE_SETS, TABLES

contrasts = ['TDP43_KD_vs_FUS_KD', 'TDP43_KD_vs_TAF15_KD', 'TDP43_KD_vs_FUS_TAF15_KD']
results = {contrast: pd.read_csv(TABLES / f'tdp43_{contrast}.tsv', sep='\t') for contrast in contrasts}
rng = np.random.default_rng(431045)
rows = []
for contrast, result in results.items():
    background = result.loc[result['pvalue'].notna(), 'stat'].dropna().to_numpy()
    for set_name, symbols in GENE_SETS.items():
        values = result.loc[result['symbol'].isin(symbols), 'stat'].dropna().to_numpy()
        if len(values) == 0:
            rows.append({'contrast': contrast, 'gene_set': set_name, 'n_genes': 0, 'mean_wald_stat': np.nan, 'two_sided_p': np.nan})
            continue
        observed = float(values.mean())
        null = np.array([rng.choice(background, size=len(values), replace=False).mean() for _ in range(10000)])
        p_upper = (1 + np.sum(null >= observed)) / (len(null) + 1)
        p_lower = (1 + np.sum(null <= observed)) / (len(null) + 1)
        rows.append({'contrast': contrast, 'gene_set': set_name, 'n_genes': len(values), 'mean_wald_stat': observed, 'two_sided_p': min(1.0, 2 * min(p_upper, p_lower))})

score_table = pd.DataFrame(rows)
score_table.to_csv(TABLES / 'tdp43_specificity_gene_set_scores.tsv', sep='\t', index=False)
print(score_table.to_string(index=False))
