from pathlib import Path
import csv
import gzip
import tarfile

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

ROOT = Path('/app')


def geo(path):
    metadata = {}
    chars = []
    with gzip.open(path, 'rt', newline='') as stream:
        reader = csv.reader(stream, delimiter='\t')
        for row in reader:
            if not row:
                continue
            if row[0] == '!Sample_title':
                metadata['title'] = row[1:]
            elif row[0] == '!Sample_geo_accession':
                metadata['accession'] = row[1:]
            elif row[0] == '!Sample_source_name_ch1':
                metadata['source'] = row[1:]
            elif row[0] == '!Sample_characteristics_ch1':
                chars.append(row[1:])
            elif row[0] == '!series_matrix_table_begin':
                header = next(reader)
                break
        values = pd.read_csv(stream, sep='\t', index_col=0, low_memory=False)
    values.columns = header[1:]
    return pd.DataFrame(metadata, index=range(len(next(iter(metadata.values()))))), pd.DataFrame(chars), values


def unchanged_group_permutation(y, control, repeats=19999, seed=417):
    rng = np.random.default_rng(seed)
    combined = np.concatenate([y, control])
    observed = abs(y.mean() - control.mean())
    exceed = 0
    for _ in range(repeats):
        permutation = rng.permutation(combined)
        exceed += abs(permutation[:len(y)].mean() - permutation[len(y):].mean()) >= observed - 1e-12
    return (exceed + 1) / (repeats + 1)


def compare(y, control, label, seed):
    result = stats.ttest_ind(y, control, equal_var=False)
    ci = result.confidence_interval(.95)
    return {
        'comparison': label,
        'n_case': len(y),
        'n_reference': len(control),
        'delta_log2': y.mean() - control.mean(),
        'CI_low': ci.low,
        'CI_high': ci.high,
        'p_welch': result.pvalue,
        'p_group_permutation': unchanged_group_permutation(y, control, seed=seed),
    }


# Series-matrix intensities are archive-provided normalized log2 signals.
meta, chars, expr = geo(ROOT/'data/raw/GSE122063_series_matrix.txt.gz')
assert list(meta.accession) == list(expr.columns)
meta['disease'] = meta.title.str.split('_').str[0].map(
    {'Control': 'Control', 'AD': 'AD', 'VaD': 'VaD'})
meta['region'] = meta.title.str.split('_').str[1]
meta['donor'] = meta.title.str.extract(r'Sample(\d+)_')[0]
print('GSE122063 technical samples\n', pd.crosstab(meta.disease, meta.region))
print('GSE122063 donors', meta.groupby('disease').donor.nunique().to_dict())
print('GSE122063 characteristics', chars.iloc[:, :2].to_string(index=False))

# Probes are verified from GPL16699's raw annotation table, not guessed from labels.
rows = []
for probe in ['21590', '28071']:
    sample = meta.assign(signal=expr.loc[probe].values)
    for keys, sub in sample.groupby(['disease', 'region', 'donor']):
        disease, region, donor = keys
        rows.append({'probe': probe, 'disease': disease, 'region': region,
                     'donor': donor, 'value': sub.signal.mean(), 'n_technical_arrays': len(sub)})
agg = pd.DataFrame(rows)
agg.to_csv(ROOT/'analysis/tables/GSE122063_MAPT_donor_level.tsv', sep='\t', index=False)
results = []
for probe in ['21590', '28071']:
    for region in ['FrontalCortex', 'TemporalCortex']:
        for reference in ['Control', 'VaD']:
            y = agg[(agg.probe == probe) & (agg.region == region) &
                    (agg.disease == 'AD')].value.to_numpy()
            c = agg[(agg.probe == probe) & (agg.region == region) &
                    (agg.disease == reference)].value.to_numpy()
            r = compare(y, c, f'AD_vs_{reference}', 411 + len(results))
            r.update(probe=probe, region=region)
            results.append(r)
r1 = pd.DataFrame(results)
r1['q_BH'] = multipletests(r1.p_welch, method='fdr_bh')[1]
r1.to_csv(ROOT/'analysis/tables/GSE122063_MAPT_results.tsv', sep='\t', index=False)
print('\nGSE122063 donor-level results\n', r1.to_string(index=False))

# Parse GPL10558 manifest once. Symbol is field 11 and probe ID field 13.
lines = {}
with tarfile.open(ROOT/'data/raw/GSE118553_RAW_new.tar') as archive:
    for member in archive.getmembers():
        seen_section = False
        with gzip.open(archive.extractfile(member), 'rt') as stream:
            for line in stream:
                if line.startswith('[Probes]'):
                    seen_section = True
                    continue
                if seen_section and line.startswith('Species\t'):
                    header = line.rstrip('\n').split('\t')
                elif seen_section and line.startswith('Homo sapiens\t'):
                    fields = line.rstrip('\n').split('\t')
                    if len(fields) > 17 and fields[11].strip() == 'MAPT':
                        lines[fields[13]] = {
                            'probe': fields[13], 'symbol': fields[11],
                            'accession': fields[10], 'sequence': fields[17],
                            'manifest': member.name,
                        }
                elif seen_section and line.startswith('['):
                    break
manifest = pd.DataFrame(lines.values()).drop_duplicates('probe')
manifest.to_csv(ROOT/'analysis/tables/GSE118553_MAPT_manifest.tsv', sep='\t', index=False)
print('\nGSE118553 MAPT probes\n', manifest.to_string(index=False))

meta2, chars2, expr2 = geo(ROOT/'data/raw/GSE118553_series_matrix.txt.gz')
assert list(meta2.accession) == list(expr2.columns)
print('GSE118553 characteristics labels', chars2.iloc[:, 0].to_string(index=False))
characteristic = {}
for _, row in chars2.iterrows():
    prefix = row.iloc[0].split(':')[0].strip().lower()
    characteristic[prefix] = row.tolist()
print('GSE118553 characteristic prefixes', list(characteristic))


def get_characteristic(prefix):
    values = characteristic[prefix]
    return pd.Series(values).str.split(':', n=1).str[1].str.strip().values


meta2['donor'] = get_characteristic('individual')
meta2['age'] = pd.to_numeric(get_characteristic('age'), errors='coerce')
meta2['region'] = get_characteristic('tissue')
meta2['disease'] = get_characteristic('disease state')
print('GSE118553 samples\n', pd.crosstab(meta2.disease, meta2.region))
print('GSE118553 matching data/metadata dimensions', expr2.shape, meta2.shape)
assert list(expr2.columns) == list(meta2.accession)
assert len(meta2) == len(get_characteristic('individual'))

probe_rows = []
for probe in manifest.probe:
    if probe not in expr2.index:
        print('PROBE ABSENT FROM MATRIX', probe)
        continue
    sample = meta2.copy()
    sample['signal'] = expr2.loc[probe].to_numpy()
    sample['probe'] = probe
    probe_rows.append(sample)
long = pd.concat(probe_rows, ignore_index=True)
long.to_csv(ROOT/'analysis/tables/GSE118553_MAPT_samples.tsv', sep='\t', index=False)
results2 = []
for (probe, region), sub in long.groupby(['probe', 'region']):
    for disease in ['AsymAD', 'AD']:
        y = sub[sub.disease == disease].signal.to_numpy()
        control = sub[sub.disease == 'control'].signal.to_numpy()
        result = compare(y, control, f'{disease}_vs_control', 733 + len(results2))
        result.update(probe=probe, region=region)
        results2.append(result)
r2 = pd.DataFrame(results2)
r2['q_BH'] = multipletests(r2.p_welch, method='fdr_bh')[1]
r2.to_csv(ROOT/'analysis/tables/GSE118553_MAPT_results.tsv', sep='\t', index=False)
print('\nGSE118553 disease-stage results\n', r2.to_string(index=False))

# Same-donor regional contrasts within AD.
paired_results = []
for probe in manifest.probe:
    for region in ['Temporal_Cortex', 'Frontal_Cortex', 'Entorhinal_Cortex']:
        cortex = long[(long.probe == probe) & (long.region == region)].groupby('donor').signal.mean()
        cerebellum = long[(long.probe == probe) & (long.region == 'Cerebellum')].groupby('donor').signal.mean()
        ad_donors = set(long[(long.region == region) & (long.disease == 'AD')].donor)
        ad_donors &= set(long[(long.region == 'Cerebellum') & (long.disease == 'AD')].donor)
        donors = sorted(ad_donors & set(cortex.index) & set(cerebellum.index))
        if len(donors) < 3:
            continue
        differences = (cortex[donors] - cerebellum[donors]).to_numpy()
        result = stats.ttest_1samp(differences, 0)
        ci = result.confidence_interval(.95)
        paired_results.append({'probe': probe, 'region': region,
                               'comparison': 'AD_cortex_minus_same_donor_cerebellum',
                               'n_donors': len(donors), 'delta_log2': differences.mean(),
                               'CI_low': ci.low, 'CI_high': ci.high, 'p_paired': result.pvalue})
paired_results = pd.DataFrame(paired_results)
paired_results.to_csv(ROOT/'analysis/tables/GSE118553_MAPT_regional_paired.tsv', sep='\t', index=False)
print('\nGSE118553 regional control\n', paired_results.to_string(index=False))
print('INTERPRETATION: RNA abundance is not modified tau, aggregation, progression, or causal evidence.')
