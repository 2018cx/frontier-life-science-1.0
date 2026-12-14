import pathlib
import sqlite3

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

DATA = pathlib.Path('/app/analysis/data/hypothalamus')
OUT = pathlib.Path('/app/analysis/outputs')
sdrf = pd.read_csv(DATA / 'E-GEOD-34673.sdrf.txt', sep='\t')
sample_column = 'Array Data File'
metadata = sdrf[[sample_column, 'FactorValue [TREATMENT]', 'FactorValue [VARIATION]', 'Comment [Sample_title]']].copy()
metadata.columns = ['sample', 'treatment', 'genotype', 'title']
metadata['sample'] = metadata['sample'].str.replace(r'\.CEL$', '', regex=True)
metadata['treatment'] = metadata.treatment.str.lower().map({'saline': 'saline', 'lipopolysaccharide from escherichia coli in a dose of 120 \ufffdg/kg body weight': 'LPS'})
# Fall back to the sample title for the encoding-damaged LPS label.
metadata.loc[metadata.title.str.contains(' LPS', case=False, na=False), 'treatment'] = 'LPS'
metadata.loc[metadata.title.str.contains(' SALINE', case=False, na=False), 'treatment'] = 'saline'
metadata.to_csv(OUT / 'hypothalamus_sample_metadata.csv', index=False)
cluster_db = sqlite3.connect('/app/analysis/data/bioc/mogene10sttranscriptcluster.db/inst/extdata/mogene10sttranscriptcluster.sqlite')
org_db = sqlite3.connect('/app/analysis/data/bioc/org.Mm.eg.db/inst/extdata/org.Mm.eg.sqlite')
probe_map = pd.read_sql_query('select probe_id, gene_id from probes', cluster_db)
gene_map = pd.read_sql_query('select g.gene_id, i.symbol from genes g join gene_info i on g._id = i._id', org_db)
probe_map = probe_map.merge(gene_map, on='gene_id', how='left')
probe_map = probe_map.dropna(subset=['symbol'])
frames = []
for _, sample in metadata.iterrows():
    frame = pd.read_csv(DATA / f"{sample['sample']}_sample_table.txt", sep='\t')
    frame['ID_REF'] = frame['ID_REF'].astype(str)
    frame = frame.merge(probe_map, left_on='ID_REF', right_on='probe_id', how='inner')
    gene_values = frame.groupby('symbol', as_index=False).VALUE.median()
    gene_values['sample'] = sample['sample']
    frames.append(gene_values)
    print(sample['sample'], sample['genotype'], sample['treatment'], 'probesets', len(frame), 'genes', len(gene_values))
long = pd.concat(frames, ignore_index=True)
matrix = long.pivot(index='symbol', columns='sample', values='VALUE')
matrix = matrix.join(metadata.set_index('sample')[['genotype', 'treatment']], how='left') if False else matrix
matrix.to_csv(OUT / 'hypothalamus_gene_level_rma_matrix.csv')
selected = ['Ptgs1', 'Ptgs2', 'Ptges', 'Ptgds', 'Ptgis', 'Ptger1', 'Ptger2', 'Ptger3', 'Ptger4', 'Adcy1', 'Adcy5', 'Prkaca', 'Il6', 'Il1b', 'Tnf', 'Fos', 'Actb', 'Gapdh']
rows = []
for gene in selected:
    if gene not in matrix.index:
        rows.append({'gene': gene, 'present': False})
        continue
    row = {'gene': gene, 'present': True}
    group_means = {}
    for genotype in ['WT', 'IL-6 KO']:
        values = {}
        for treatment in ['saline', 'LPS']:
            samples = metadata.query('genotype == @genotype and treatment == @treatment')['sample'].tolist()
            values[treatment] = matrix.loc[gene, samples].to_numpy(dtype=float)
            group_means[f'{genotype}_{treatment}_mean'] = float(np.mean(values[treatment]))
            group_means[f'{genotype}_{treatment}_n'] = len(values[treatment])
        row[f'{genotype}_LPS_minus_saline'] = float(np.mean(values['LPS']) - np.mean(values['saline']))
        row[f'{genotype}_welch_p'] = float(stats.ttest_ind(values['LPS'], values['saline'], equal_var=False).pvalue)
    row['interaction_LPS_response_WT_minus_KO'] = row['WT_LPS_minus_saline'] - row['IL-6 KO_LPS_minus_saline']
    row.update(group_means)
    rows.append(row)
results = pd.DataFrame(rows)
valid = results.get('WT_welch_p', pd.Series(dtype=float)).notna()
results.loc[valid, 'WT_bh_q'] = multipletests(results.loc[valid, 'WT_welch_p'], method='fdr_bh')[1]
results.loc[valid, 'KO_bh_q'] = multipletests(results.loc[valid, 'IL-6 KO_welch_p'], method='fdr_bh')[1]
results.to_csv(OUT / 'hypothalamus_selected_gene_statistics.csv', index=False)
print('\nSAMPLE GROUPS')
print(metadata.groupby(['genotype', 'treatment']).size().to_string())
print('\nSELECTED GENES')
print(results.to_string(index=False))
