from pathlib import Path
import json
import re
import tarfile

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf

ROOT = Path('/app')
with tarfile.open(ROOT/'data/raw/PXD047324_BA09_searches.tgz') as archive:
    prefix = 'Erika_BA09_searches_Uniprot202004_DeqMS_phospho_v2-3_20200929_11.55/'
    ptm = pd.read_csv(archive.extractfile(prefix+'ptm_peptidetable.txt'), sep='\t')
    psm = pd.read_csv(archive.extractfile(prefix+'ptm_psmtable.txt'), sep='\t', low_memory=False)
    protein = pd.read_csv(archive.extractfile(prefix+'proteins_table.txt'), sep='\t')

# Metadata are cross-checked to the sample names in protein channels, not inferred from intensities.
metadata_columns = [x for x in protein.columns if re.fullmatch(
    r'[DPAc]_.+_set[1-4]_tmt10plex_(12[78][NC]|129[NC]|130[NC])', x)]
print('Protein-channel sample labels\n', '\n'.join(metadata_columns))
meta = pd.DataFrame([
    ('DLB', 1, 1, '127N'), ('DLB', 2, 1, '127C'), ('PDD', 1, 1, '128N'),
    ('Control', 1, 1, '128C'), ('Control', 2, 1, '129N'), ('PDD', 2, 1, '129C'),
    ('AD', 1, 1, '130N'), ('AD', 2, 1, '130C'),
    ('PDD', 3, 2, '127N'), ('Control', 3, 2, '127C'), ('DLB', 3, 2, '128N'),
    ('PDD', 4, 2, '128C'), ('DLB', 4, 2, '129N'), ('AD', 3, 2, '129C'),
    ('Control', 4, 2, '130N'), ('AD', 4, 2, '130C'),
    ('DLB', 5, 3, '127N'), ('PDD', 5, 3, '127C'), ('AD', 5, 3, '128N'),
    ('DLB', 6, 3, '128C'), ('Control', 5, 3, '129N'), ('AD', 6, 3, '129C'),
    ('Control', 6, 3, '130N'), ('PDD', 6, 3, '130C'),
    ('AD', 7, 4, '127N'), ('Control', 7, 4, '127C'), ('Control', 8, 4, '128N'),
    ('DLB', 7, 4, '128C'), ('PDD', 7, 4, '129N'), ('AD', 8, 4, '129C'),
    ('PDD', 8, 4, '130N'), ('AD', 9, 4, '130C')],
    columns=['group', 'within_group', 'set', 'channel'])
meta['donor'] = meta.group+'_'+meta.within_group.astype(str)
assert len(meta) == len(metadata_columns) == 32
for _, donor in meta.iterrows():
    expected = sorted([x for x in metadata_columns if
                       x.endswith(f"_set{donor.set}_tmt10plex_{donor.channel}")])
    assert len(expected) == 1
    label = expected[0].split('_')[1]
    group_map = {'AD': 'AD', 'ctrl': 'Control', 'DLB': 'DLB', 'PDD': 'PDD'}
    assert group_map[label] == donor.group, (expected[0], donor)
print('Sample sizes', meta.groupby('group').size().to_dict())

# A per-plex global median centering is tested for stable interpretation; no extra log transform.
uncentered_values = ptm[[f'set{s}_tmt10plex_{c}' for s in range(1,5)
                         for c in ['126','127N','127C','128N','128C','129N','129C','130N','130C','131']]]
plex_medians = pd.Series({s: pd.Series(np.concatenate([
    ptm[[x for x in ptm.columns if re.fullmatch(fr'set{s}_tmt10plex_(126|131|12[78][NC]|129[NC]|130[NC])', x)]].to_numpy().ravel()
])).median() for s in range(1,5)})
print('Per-plex median', plex_medians.to_dict(), 'max across-plex spread', plex_medians.max()-plex_medians.min())
print('Applying per-plex global-median centering as batch sensitivity model; intensities were already log2.')
for s in range(1,5):
    columns = [x for x in ptm.columns if re.fullmatch(fr'set{s}_tmt10plex_(126|131|12[78][NC]|129[NC]|130[NC])', x)]
    ptm[columns] = ptm[columns]-plex_medians[s]

all_tau = ptm[ptm['Protein(s)'].str.contains(r'sp\|P10636\|', regex=True, na=False)].copy()
print('Canonical MAPT rows', len(all_tau), 'any P10636 rows', len(ptm[ptm['Protein(s)'].str.contains('P10636', na=False)]))
features = []
for _, row in all_tau.iterrows():
    record = {'feature': row['Peptide sequence']}
    for s in range(1, 5):
        record[f'FLR_set{s}'] = row[f'set{s}_FLR']
    for disease in ['AD', 'DLB', 'PDD']:
        records = []
        for _, donor in meta.iterrows():
            value = row[f'set{donor.set}_tmt10plex_{donor.channel}']
            if pd.notna(value) and donor.group in [disease, 'Control']:
                records.append({'value': float(value), 'group': donor.group,
                                'set': donor.set, 'donor': donor.donor})
        data = pd.DataFrame(records)
        if data.empty:
            continue
        y = data.loc[data.group == disease, 'value']
        control = data.loc[data.group == 'Control', 'value']
        if len(y) < 2 or len(control) < 2:
            continue
        record[f'{disease}_delta'] = y.mean()-control.mean()
        result = stats.ttest_ind(y, control, equal_var=False)
        record[f'{disease}_p'] = result.pvalue
        interval = result.confidence_interval(.95)
        record[f'{disease}_CI_low'] = interval.low
        record[f'{disease}_CI_high'] = interval.high
        if len(data) == 17:
            data['y'] = data.value
            data['case'] = (data.group == disease).astype(int)
            model = smf.ols('y ~ case + C(set)', data=data).fit()
            record[f'{disease}_plex_delta'] = model.params['case']
            record[f'{disease}_plex_p'] = model.pvalues['case']
    features.append(record)

features = pd.DataFrame(features)
for disease in ['AD', 'DLB', 'PDD']:
    missing = features[disease+'_p'].isna()
    features[disease+'_q_tau_family'] = np.nan
    features.loc[~missing,disease+'_q_tau_family'] = multipletests(
        features.loc[~missing,disease+'_p'], method='fdr_bh')[1]
features = features.sort_values('AD_p')
features.to_csv(ROOT/'analysis/tables/PXD047324_canonical_tau_sensitivity.tsv', sep='\t', index=False)
print('Top canonical tau family features\n', features.head(15).to_string(index=False))
print('Tau-family q<0.05', {d: int((features[d+'_q_tau_family'] < .05).sum()) for d in ['AD','DLB','PDD']})

global_stats = pd.read_csv(ROOT/'analysis/tables/PXD047324_phospho_all_stats.tsv', sep='\t')
features['AD_q_global'] = features.feature.map(global_stats.set_index('feature').AD_q.to_dict())
print('Canonical target global-q', features.iloc[0][['feature','AD_delta','AD_p','AD_q_tau_family','AD_q_global']].to_dict())

leading = features.iloc[0].feature
row = ptm[ptm['Peptide sequence'].eq(leading)].iloc[0]
donor_values = []
for _, donor in meta.iterrows():
    donor_values.append({'donor': donor.donor, 'group': donor.group, 'set': donor.set,
                         'channel': donor.channel,
                         'value': row[f'set{donor.set}_tmt10plex_{donor.channel}']})
donor_values = pd.DataFrame(donor_values)
donor_values.to_csv(ROOT/'analysis/tables/PXD047324_leading_tau_donor_values.tsv', sep='\t', index=False)
print('\nLeading triple-phosphopeptide donor values\n', donor_values.to_string(index=False))
ad = donor_values.group.eq('AD')
other = donor_values.group.isin(['DLB','PDD'])
print('Target contrasts', {
    'AD_control': donor_values.loc[ad,'value'].mean()-donor_values.loc[donor_values.group.eq('Control'),'value'].mean(),
    'AD_DLBandPDD': donor_values.loc[ad,'value'].mean()-donor_values.loc[other,'value'].mean()})

# Held-out label permutation with fixed group sizes and measured plex composition.
def permutation_test(data, case_mask, reference_mask):
    labels = np.where(case_mask, 'case', np.where(reference_mask, 'reference', 'unused'))
    values = data.value.to_numpy()
    case = values[labels == 'case']
    reference = values[labels == 'reference']
    return stats.permutation_test((case, reference), lambda x,y: np.mean(x)-np.mean(y),
        permutation_type='independent', n_resamples=99999, alternative='two-sided',
        random_state=np.random.default_rng(882)).pvalue

full_p = permutation_test(donor_values, ad, ~ad)
full_other_p = permutation_test(donor_values, ad, other)
print('Label permutation p, AD-control', full_p, 'AD-other-dementia', full_other_p)
loo = []
for donor in donor_values[ad].donor:
    d = donor_values[donor_values.donor != donor]
    current_ad = d.group.eq('AD')
    loo.append({'dropped_AD': donor, 'n_AD': int(current_ad.sum()),
                'delta': d.loc[current_ad,'value'].mean()-d.loc[d.group.eq('Control'),'value'].mean(),
                'welch_p': stats.ttest_ind(d.loc[current_ad,'value'], d.loc[d.group.eq('Control'),'value'], equal_var=False).pvalue})
loo = pd.DataFrame(loo)
loo.to_csv(ROOT/'analysis/tables/PXD047324_leading_tau_LOO.tsv', sep='\t', index=False)
print('\nLeave one AD out\n', loo.to_string(index=False))

psm_rows = psm[psm.Peptide.eq(leading)]
print('\nPSM localization', 'n=', len(psm_rows), 'FLR range=',
      psm_rows['Top PTM FLR'].min(), psm_rows['Top PTM FLR'].max())
print(psm_rows[['Peptide','Biological set','Fraction','Top PTM score','Top PTM FLR',
                'High-scoring PTMs']].to_string(index=False))
print('PSM FLR >=0.05 count', (psm_rows['Top PTM FLR'] >= .05).sum())

sequence = json.load(open(ROOT/'analysis/mapt_uniprot.json'))[0]['sequence']['sequence']
peptide = leading.split('_')[0]
start = sequence.find(peptide)
assert start >= 0
mods = leading.split('_Phospho:')[1].split(',')
positions = [start+int(re.sub(r'\D', '', x)) for x in mods]
print('Native mapping', {'isoform_length': len(sequence), 'start_1based': start+1,
                         'end_1based': start+len(peptide),
                         'modified_positions_1based': positions,
                         'residues': ''.join(sequence[x-1] for x in positions)})
print('LIMITATION: peptide-state association is not histologic burden, clinical progression, tau-specific causality, or site-level kinase mechanism.')
