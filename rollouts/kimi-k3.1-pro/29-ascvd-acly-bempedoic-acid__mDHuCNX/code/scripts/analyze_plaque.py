import gzip
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import mannwhitneyu
import statsmodels.formula.api as smf

ROOT = Path('/app/analysis')
MATRIX = ROOT / 'data/geo/GSE100927_series_matrix.txt.gz'


def parse_column(line):
    return [x.strip('"') for x in line.strip().split('\t')]


metadata_keys = {}
with gzip.open(MATRIX, 'rt') as stream:
    for line in stream:
        if line.startswith('!Sample_geo_accession') or line.startswith('!Sample_title') or line.startswith('!Sample_source_name_ch1') or line.startswith('!Sample_characteristics_ch1'):
            key, value = line.strip().split('\t', 1)
            metadata_keys.setdefault(key, []).append(parse_column(value))
        if line.startswith('ID_REF'):
            break

sample_ids = metadata_keys['!Sample_geo_accession'][0]
matrix = pd.read_csv(MATRIX, sep='\t', comment='!', index_col=0)
assert matrix.columns.tolist() == sample_ids

platform_path = ROOT / 'data/geo/GPL17077_28099355.txt'
platform_table = []
with platform_path.open() as stream:
    reading = False
    for line in stream:
        if line.startswith('!platform_table_begin'):
            reading = True
            header = next(stream).strip().split('\t')
            continue
        if line.startswith('!platform_table_end'):
            break
        if reading:
            platform_table.append(dict(zip(header, line.rstrip('\n').split('\t'))))
annotations = pd.DataFrame(platform_table)
acly_annotation = annotations[annotations['GENE_SYMBOL'] == 'ACLY']
assert len(acly_annotation) == 1
probe = acly_annotation.iloc[0]['ID']
assert probe in matrix.index

metadata = pd.DataFrame({'sample': sample_ids,
                         'title': metadata_keys['!Sample_title'][0],
                         'source': metadata_keys['!Sample_source_name_ch1'][0],
                         'acly': matrix.loc[probe].values})
metadata['lesion'] = metadata.source.str.startswith('Atherosclerotic')
metadata['artery'] = metadata.source.str.extract(r'(carotid|femoral|infra-popliteal)', expand=False).str.capitalize()
print('Design counts (lesions versus donor controls):')
print(metadata.groupby(['artery', 'lesion']).size().unstack(fill_value=0))
print(f'ACLY probe: {probe}, {acly_annotation.iloc[0]["GENE_NAME"]}')
for artery, frame in metadata.groupby('artery', sort=False):
    lesion = frame.loc[frame.lesion, 'acly']
    control = frame.loc[~frame.lesion, 'acly']
    print(artery, 'n lesion/control=', len(lesion), len(control),
          'means=', lesion.mean(), control.mean(),
          'difference lesion-control=', lesion.mean() - control.mean(),
          'two-sided Mann-Whitney P=', mannwhitneyu(lesion, control, alternative='two-sided').pvalue)
fit = smf.ols('acly ~ lesion + C(artery)', metadata).fit(cov_type='HC3')
print('\nHC3 OLS model, lesion is coded True (1), site as fixed effect:')
print(fit.summary())
metadata.to_csv(ROOT / 'tables/GSE100927_ACLY_samples.csv', index=False)

rng = np.random.default_rng(20261217)
true = fit.params['lesion[T.True]']
null = []
for _ in range(10000):
    permuted = metadata[['artery', 'lesion', 'acly']].copy()
    permuted['lesion'] = rng.permutation(metadata.lesion.values)
    permuted_fit = smf.ols('acly ~ lesion + C(artery)', permuted).fit()
    null.append(permuted_fit.params['lesion[T.True]'])
p_perm = (np.sum(np.abs(null) >= abs(true)) + 1) / (len(null) + 1)
print(f'Global label permutation, 10,000 shuffles: effect={true:.6f}: P={p_perm:.6g}')
summary = {'probe': probe, 'site_adjusted_delta': true, 'hc3_se': fit.bse['lesion[T.True]'], 'hc3_p': fit.pvalues['lesion[T.True]'], 'permutation_p': p_perm}
(ROOT / 'tables/GSE100927_ACLY_result.txt').write_text('\n'.join(f'{k}: {v}' for k, v in summary.items()) + '\n')

sns.set_theme(style='whitegrid')
fig, axes = plt.subplots(1, 3, figsize=(11, 4), sharey=True)
for axis, (artery, frame) in zip(axes, metadata.groupby('artery', sort=False)):
    sns.boxplot(data=frame, x='lesion', y='acly', ax=axis, color='white')
    sns.stripplot(data=frame, x='lesion', y='acly', color='#20639b', jitter=.15, alpha=.7, ax=axis)
    axis.set_title(artery)
    axis.set_xlabel('Atherosclerotic lesion')
    axis.set_ylabel('ACLY array normalized signal' if artery == 'Carotid' else '')
    axis.tick_params(axis='x', rotation=25)
fig.suptitle('GSE100927: observational lesion versus donor-control comparison')
fig.tight_layout()
fig.savefig(ROOT / 'figures/GSE100927_ACLY_by_site.png', dpi=180)
fig.savefig(ROOT / 'figures/GSE100927_ACLY_by_site.svg')
