import numpy as np
import pandas as pd

from common import GENE_SETS, TABLES

groups = ['TDP43_KD', 'FUS_KD', 'TAF15_KD', 'FUS_TAF15_KD']
results = {group: pd.read_csv(TABLES / f'tdp43_{group}_vs_Scramble.tsv', sep='\t') for group in groups}

rng = np.random.default_rng(431044)
rows = []
for group, result in results.items():
    background = result.loc[result['pvalue'].notna(), 'stat'].dropna().to_numpy()
    for set_name, symbols in GENE_SETS.items():
        values = result.loc[result['symbol'].isin(symbols), 'stat'].dropna().to_numpy()
        if len(values) == 0:
            rows.append({'contrast': group, 'gene_set': set_name, 'n_genes': 0, 'mean_wald_stat': np.nan, 'two_sided_p': np.nan})
            continue
        observed = float(values.mean())
        null = np.array([rng.choice(background, size=len(values), replace=False).mean() for _ in range(10000)])
        p_upper = (1 + np.sum(null >= observed)) / (len(null) + 1)
        p_lower = (1 + np.sum(null <= observed)) / (len(null) + 1)
        rows.append({'contrast': group, 'gene_set': set_name, 'n_genes': len(values), 'mean_wald_stat': observed, 'two_sided_p': min(1.0, 2 * min(p_upper, p_lower))})

score_table = pd.DataFrame(rows)
score_table.to_csv(TABLES / 'tdp43_gene_set_controls.tsv', sep='\t', index=False)

selected = list(dict.fromkeys(['TARDBP', 'FUS', 'TAF15', 'TYK2', 'JAK1', 'STAT1', 'STAT2', 'IRF7', 'IRF9', 'ISG15', 'IFI6', 'IFIT1', 'MX1', 'MX2', 'OAS1', 'RSAD2', 'USP18', 'MAP2', 'SNAP25', 'RBFOX3', 'SYN1'] + sum(GENE_SETS.values(), [])))
gene_rows = []
for group, result in results.items():
    subset = result.loc[result['symbol'].isin(selected), ['symbol', 'log2FoldChange', 'pvalue', 'padj']].copy()
    subset['contrast'] = group
    gene_rows.append(subset)
pd.concat(gene_rows).to_csv(TABLES / 'tdp43_selected_gene_controls.tsv', sep='\t', index=False)

print(score_table.pivot(index='gene_set', columns='contrast', values='mean_wald_stat').to_string())
print(score_table.pivot(index='gene_set', columns='contrast', values='two_sided_p').to_string())
print(pd.concat(gene_rows).pivot(index='symbol', columns='contrast', values='log2FoldChange').sort_values('TDP43_KD').to_string())
