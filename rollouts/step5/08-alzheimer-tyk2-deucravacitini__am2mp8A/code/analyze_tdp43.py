import json
import warnings

import numpy as np
import pandas as pd
from common import GENE_SETS, LOGS, PROCESSED, RAW, TABLES

warnings.filterwarnings('ignore', category=FutureWarning)

sample_files = sorted(RAW.glob('GSM205*.csv'))
counts_by_sample = {}
sample_meta = []

for path in sample_files:
    sample_id = path.name.split('_')[0]
    frame = pd.read_csv(path)
    frame['gene_id'] = frame['Geneid'].str.split('.').str[0]
    gene_counts = frame.groupby('gene_id', sort=False)['TDP43_shRNA_1' if 'TDP43_shRNA_1' in frame.columns else frame.columns[1]].sum()
    counts_by_sample[sample_id] = gene_counts
    sample_meta.append({'sample_id': sample_id, 'file': path.name})

counts = pd.DataFrame(counts_by_sample)
counts.index.name = 'gene_id'

sdrf = pd.read_csv(RAW / 'E-GEOD-77702.sdrf.txt', sep='\t')
sdrf['sample_id'] = sdrf['Source Name'].str.split().str[0]
sdrf = sdrf.set_index('sample_id').loc[counts.columns]

metadata = pd.DataFrame(index=counts.columns)
metadata['genotype'] = sdrf['Characteristics [genotype]'].str.strip()
metadata['shRNA'] = sdrf['Characteristics [shRNA]'].str.strip()
metadata['source_name'] = sdrf['Comment [Sample_source_name]'].str.strip()

isogenic_groups = {
    'Scramble': 'Scramble Knockdown',
    'TDP43_KD': 'TDP43 Knockdown',
    'FUS_KD': 'FUS Knockdown',
    'TAF15_KD': 'TAF15 Knockdown',
    'FUS_TAF15_KD': 'FUS and TAF15 Knockdown',
}
reverse_groups = {value: key for key, value in isogenic_groups.items()}
metadata['group'] = metadata['genotype'].map(reverse_groups)
metadata = metadata.loc[metadata['group'].notna()].copy()
counts = counts.loc[:, metadata.index]

metadata.to_csv(TABLES / 'tdp43_sample_metadata.tsv', sep='\t')
counts.to_pickle(PROCESSED / 'tdp43_gene_counts.pkl')

gene_map = pd.read_csv(PROCESSED / 'ensembl110_gene_map.tsv', sep='\t', names=['gene_id', 'symbol'])
gene_map = gene_map.drop_duplicates('gene_id').set_index('gene_id')['symbol']
counts_symbols = counts.copy()
counts_symbols.index = counts_symbols.index.map(gene_map)
counts_symbols = counts_symbols.loc[counts_symbols.index.notna()]
counts_symbols = counts_symbols.groupby(level=0, sort=False).sum()
counts_symbols.to_pickle(PROCESSED / 'tdp43_symbol_counts.pkl')

from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

filtered = counts_symbols.loc[counts_symbols.sum(axis=1) >= 10].copy()
design_metadata = metadata.copy()
design_metadata['group'] = pd.Categorical(design_metadata['group'], categories=['Scramble', 'TDP43_KD', 'FUS_KD', 'TAF15_KD', 'FUS_TAF15_KD'])

dds = DeseqDataSet(
    counts=filtered.T,
    metadata=design_metadata,
    design='~ group',
    refit_cooks=False,
    n_cpus=4,
)
dds.deseq2()

all_results = {}
contrast_rows = []
for group in ['TDP43_KD', 'FUS_KD', 'TAF15_KD', 'FUS_TAF15_KD']:
    stats = DeseqStats(dds, contrast=['group', group, 'Scramble'], alpha=0.05, independent_filter=True, n_cpus=4)
    stats.summary()
    result = stats.results_df.copy()
    result['symbol'] = result.index
    result['contrast'] = f'{group}_vs_Scramble'
    result.to_csv(TABLES / f'tdp43_{group}_vs_Scramble.tsv', sep='\t', index=False)
    all_results[group] = result
    contrast_rows.append({'contrast': group, 'tested_genes': int(result['pvalue'].notna().sum()), 'fdr_005': int((result['padj'] < 0.05).sum())})

pd.DataFrame(contrast_rows).to_csv(TABLES / 'tdp43_contrast_summary.tsv', sep='\t', index=False)

specificity_contrasts = {
    'TDP43_KD_vs_FUS_KD': ('TDP43_KD', 'FUS_KD'),
    'TDP43_KD_vs_TAF15_KD': ('TDP43_KD', 'TAF15_KD'),
    'TDP43_KD_vs_FUS_TAF15_KD': ('TDP43_KD', 'FUS_TAF15_KD'),
}
specificity_rows = []
for label, (test_group, reference_group) in specificity_contrasts.items():
    stats = DeseqStats(dds, contrast=['group', test_group, reference_group], alpha=0.05, independent_filter=True, n_cpus=4)
    stats.summary()
    result = stats.results_df.copy()
    result['symbol'] = result.index
    result['contrast'] = label
    result.to_csv(TABLES / f'tdp43_{label}.tsv', sep='\t', index=False)
    specificity_rows.append({'contrast': label, 'tested_genes': int(result['pvalue'].notna().sum()), 'fdr_005': int((result['padj'] < 0.05).sum())})
pd.DataFrame(specificity_rows).to_csv(TABLES / 'tdp43_specificity_contrast_summary.tsv', sep='\t', index=False)

selected_symbols = list(dict.fromkeys(['TARDBP'] + sum(GENE_SETS.values(), [])))
selected = all_results['TDP43_KD'].loc[all_results['TDP43_KD']['symbol'].isin(selected_symbols)].copy()
selected.to_csv(TABLES / 'tdp43_selected_genes.tsv', sep='\t', index=False)

background = all_results['TDP43_KD'].loc[all_results['TDP43_KD']['pvalue'].notna(), 'stat'].to_numpy()
rng = np.random.default_rng(431043)
score_rows = []
for set_name, symbols in GENE_SETS.items():
    result = all_results['TDP43_KD']
    values = result.loc[result['symbol'].isin(symbols), 'stat'].dropna()
    if len(values) == 0:
        score_rows.append({'gene_set': set_name, 'n_genes': 0, 'mean_wald_stat': np.nan, 'null_mean': np.nan, 'null_sd': np.nan, 'p_upper': np.nan, 'p_lower': np.nan, 'two_sided_p': np.nan, 'symbols': ''})
        continue
    observed = float(values.mean())
    null_means = np.array([rng.choice(background, size=len(values), replace=False).mean() for _ in range(10000)])
    p_upper = float((1 + np.sum(null_means >= observed)) / (len(null_means) + 1))
    p_lower = float((1 + np.sum(null_means <= observed)) / (len(null_means) + 1))
    score_rows.append({
        'gene_set': set_name,
        'n_genes': len(values),
        'mean_wald_stat': observed,
        'null_mean': float(null_means.mean()),
        'null_sd': float(null_means.std(ddof=1)),
        'p_upper': p_upper,
        'p_lower': p_lower,
        'two_sided_p': min(1.0, 2 * min(p_upper, p_lower)),
        'symbols': ','.join(result.loc[result['symbol'].isin(symbols), 'symbol'].dropna().tolist()),
    })

pd.DataFrame(score_rows).to_csv(TABLES / 'tdp43_gene_set_scores.tsv', sep='\t', index=False)

normalized = pd.DataFrame(dds.layers['normed_counts'].T, index=filtered.index, columns=filtered.columns)
manual_rows = []
for set_name, symbols in GENE_SETS.items():
    present = [symbol for symbol in symbols if symbol in normalized.index]
    score = np.log2(normalized.loc[present].T + 1).mean(axis=1)
    group_score = score.groupby(metadata.loc[score.index, 'group']).mean()
    manual_rows.append({'gene_set': set_name, 'n_genes': len(present), **{group: float(value) for group, value in group_score.items()}})
pd.DataFrame(manual_rows).to_csv(TABLES / 'tdp43_mean_log2_cpm_scores.tsv', sep='\t', index=False)

summary = {
    'input_files': len(sample_files),
    'isogenic_samples': len(metadata),
    'group_counts': metadata['group'].value_counts().to_dict(),
    'raw_features': int(counts.shape[0]),
    'mapped_symbol_features': int(counts_symbols.shape[0]),
    'filtered_features': int(filtered.shape[0]),
    'gene_sets': GENE_SETS,
}
with open(LOGS / 'tdp43_summary.json', 'w') as handle:
    json.dump(summary, handle, indent=2)

print(json.dumps(summary, indent=2))
print(pd.DataFrame(score_rows)[['gene_set', 'n_genes', 'mean_wald_stat', 'two_sided_p']].to_string(index=False))
print(selected[['symbol', 'baseMean', 'log2FoldChange', 'stat', 'pvalue', 'padj']].sort_values('symbol').to_string(index=False))
