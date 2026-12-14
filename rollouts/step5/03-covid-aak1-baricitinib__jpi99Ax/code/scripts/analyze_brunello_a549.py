import json
import pathlib
import re

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

ROOT = pathlib.Path('/app/analysis')
RES = ROOT / 'results'
RAW = ROOT / 'raw' / 'fastq_brunello_a549'
SAMPLES = {
    'infected_c1': ('A549_ACE2_Cas9KO_infected_construct1', 'SRR17761012'),
    'uninfected_c1': ('A549_ACE2_Cas9KO_uninfected_construct1', 'SRR17761013'),
    'infected_c2': ('A549_ACE2_Cas9KO_infected_construct2', 'SRR17761011'),
    'uninfected_c2': ('A549_ACE2_Cas9KO_uninfected_construct2', 'SRR17761014'),
}
GENES = ['AAK1', 'ACE2', 'CTSL', 'GAK', 'BMP2K', 'TMEM41B']

counts = {}
totals = {}
for sample, (label, run) in SAMPLES.items():
    path = RES / f'{label}_panel_counts.tsv'
    df = pd.read_csv(path, sep='\t', header=None, names=['gene', 'guide', 'count'])
    counts[sample] = {(row.gene, row.guide): int(row.count) for row in df.itertuples()}
    stderr = pathlib.Path(str(path).replace('_panel_counts.tsv', '_panel_count.stderr')).read_text()
    match = re.search(r'#PARSED_GUIDE_READS\t(\d+)', stderr)
    if not match:
        raise RuntimeError(f'no parsed total for {sample}')
    totals[sample] = int(match.group(1))

candidates = pd.read_csv(ROOT / 'raw/genome/brunello_panel_candidates.tsv', sep='\t')
rows = []
for row in candidates.itertuples():
    key = (row.gene, row.guide)
    values = {sample: counts[sample].get(key, 0) for sample in SAMPLES}
    cpm = {sample: values[sample] / totals[sample] * 1e6 for sample in SAMPLES}
    record = {'gene': row.gene, 'guide': row.guide, 'strand': row.strand, 'start': row.start, 'end': row.end}
    record.update({f'{sample}_count': value for sample, value in values.items()})
    record.update({f'{sample}_CPM': value for sample, value in cpm.items()})
    for construct in ['c1', 'c2']:
        infected = cpm[f'infected_{construct}']
        uninfected = cpm[f'uninfected_{construct}']
        record[f'{construct}_log2FC_infected_vs_uninfected'] = float(np.log2((infected + 0.1) / (uninfected + 0.1)))
    rows.append(record)

all_df = pd.DataFrame(rows)
library_mask = (
    (all_df['uninfected_c1_count'] >= 5)
    & (all_df['uninfected_c2_count'] >= 5)
    & (~all_df['guide'].str.contains(r'A{8}|C{8}|G{8}|T{8}', regex=True))
)
library_df = all_df.loc[library_mask].copy()
library_df['median_construct_log2FC'] = library_df[['c1_log2FC_infected_vs_uninfected', 'c2_log2FC_infected_vs_uninfected']].median(axis=1)
library_df['mean_construct_log2FC'] = library_df[['c1_log2FC_infected_vs_uninfected', 'c2_log2FC_infected_vs_uninfected']].mean(axis=1)
library_df.to_csv(RES / 'brunello_a549_library_guide_metrics.csv', index=False)

summaries = []
for gene in GENES:
    gene_df = library_df.loc[library_df['gene'].eq(gene)]
    summary = {
        'gene': gene,
        'n_library_guides': int(len(gene_df)),
        'uninfected_c1_total_counts': int(gene_df['uninfected_c1_count'].sum()),
        'uninfected_c2_total_counts': int(gene_df['uninfected_c2_count'].sum()),
    }
    for construct in ['c1', 'c2']:
        col = f'{construct}_log2FC_infected_vs_uninfected'
        summary[f'{construct}_median_log2FC'] = float(gene_df[col].median()) if len(gene_df) else None
        summary[f'{construct}_fraction_guides_log2FC_above_1'] = float((gene_df[col] > 1).mean()) if len(gene_df) else None
        summary[f'{construct}_fraction_guides_log2FC_below_minus1'] = float((gene_df[col] < -1).mean()) if len(gene_df) else None
    summary['median_of_construct_medians_log2FC'] = float(np.median([
        summary['c1_median_log2FC'], summary['c2_median_log2FC']
    ])) if len(gene_df) else None
    if len(gene_df) >= 2:
        summary['guide_log2FC_pearson_across_constructs'] = float(pearsonr(
            gene_df['c1_log2FC_infected_vs_uninfected'],
            gene_df['c2_log2FC_infected_vs_uninfected'],
        ).statistic)
        summary['guide_log2FC_spearman_across_constructs'] = float(spearmanr(
            gene_df['c1_log2FC_infected_vs_uninfected'],
            gene_df['c2_log2FC_infected_vs_uninfected'],
        ).statistic)
    else:
        summary['guide_log2FC_pearson_across_constructs'] = None
        summary['guide_log2FC_spearman_across_constructs'] = None
    summaries.append(summary)

summary_df = pd.DataFrame(summaries)
summary_df.to_csv(RES / 'brunello_a549_gene_summary.csv', index=False)
result = {
    'samples': SAMPLES,
    'parsed_guide_read_totals': totals,
    'library_guide_rule': 'present with at least 5 counts in both uninfected construct controls and no homopolymer run of 8 or more',
    'gene_summary': summaries,
}
(RES / 'brunello_a549_analysis.json').write_text(json.dumps(result, indent=2) + '\n')
print('Parsed guide-read totals:', json.dumps(totals, indent=2))
print(summary_df.to_string(index=False))
print('\nLibrary guides:')
print(library_df[['gene', 'guide', 'uninfected_c1_count', 'infected_c1_count', 'uninfected_c2_count', 'infected_c2_count', 'c1_log2FC_infected_vs_uninfected', 'c2_log2FC_infected_vs_uninfected', 'median_construct_log2FC']].sort_values(['gene', 'median_construct_log2FC']).to_string(index=False))
