import pathlib

import numpy as np
import pandas as pd
from openpyxl import load_workbook
from scipy import stats
from statsmodels.stats.multitest import multipletests

SOURCE = pathlib.Path('/app/analysis/data/NIHMS1634961-supplement-2.xlsx')
OUT = pathlib.Path('/app/analysis/outputs')
workbook = load_workbook(SOURCE, read_only=True, data_only=True)

def read_sheet(name):
    sheet = workbook[name]
    rows = sheet.iter_rows(values_only=True)
    next(rows)
    header = next(rows)
    samples = [str(value) for value in header[1:9]]
    data = []
    for row in rows:
        if row[0] is None:
            continue
        values = [np.nan if value is None else float(value) for value in row[1:9]]
        data.append([str(row[0])] + values)
    frame = pd.DataFrame(data, columns=['gene'] + samples).set_index('gene')
    return frame.groupby(level=0, sort=False).mean()

input_tpm = read_sheet('Suppl table S1A')
ip_tpm = read_sheet('Suppl table S2A')
input_tpm.to_csv(OUT / 'nociceptor_raw_input_tpm.csv')
ip_tpm.to_csv(OUT / 'nociceptor_raw_ip_tpm.csv')
selected = [
    'Ptgs1', 'Ptgs2', 'Ptges', 'Ptgds', 'Ptgis', 'Tbxas1', 'Pla2g4a',
    'Ptger1', 'Ptger2', 'Ptger3', 'Ptger4',
    'Adcy1', 'Adcy2', 'Adcy3', 'Adcy4', 'Adcy5', 'Adcy6', 'Adcy7', 'Adcy8', 'Adcy9',
    'Prkaca', 'Prkacb', 'Prkar1a', 'Prkar2a',
    'Scn10a', 'Trpv1', 'Calca', 'Ntrk1', 'Ntrk2', 'Atf3', 'Fos', 'Jun', 'Gapdh', 'Actb',
]
rows = []
for gene in selected:
    if gene not in input_tpm.index or gene not in ip_tpm.index:
        rows.append({'gene': gene, 'present_in_both_tables': False})
        continue
    female_input = input_tpm.loc[gene, [f'F{i}-IN' for i in range(1, 5)]].to_numpy(dtype=float)
    male_input = input_tpm.loc[gene, [f'M{i}-IN' for i in range(1, 5)]].to_numpy(dtype=float)
    female_ip = ip_tpm.loc[gene, [f'F{i}-IP' for i in range(1, 5)]].to_numpy(dtype=float)
    male_ip = ip_tpm.loc[gene, [f'M{i}-IP' for i in range(1, 5)]].to_numpy(dtype=float)
    female_te = np.log2((female_ip + 0.1) / (female_input + 0.1))
    male_te = np.log2((male_ip + 0.1) / (male_input + 0.1))
    input_p = stats.ttest_ind(np.log2(female_input + 0.1), np.log2(male_input + 0.1), equal_var=False).pvalue if np.ptp(np.r_[female_input, male_input]) > 0 else 1.0
    ip_p = stats.ttest_ind(np.log2(female_ip + 0.1), np.log2(male_ip + 0.1), equal_var=False).pvalue if np.ptp(np.r_[female_ip, male_ip]) > 0 else 1.0
    te_p = stats.ttest_ind(female_te, male_te, equal_var=False).pvalue
    rows.append({
        'gene': gene,
        'present_in_both_tables': True,
        'female_input_mean_tpm': female_input.mean(),
        'male_input_mean_tpm': male_input.mean(),
        'input_log2_male_over_female': np.log2((male_input.mean() + 0.1) / (female_input.mean() + 0.1)),
        'input_welch_p': input_p,
        'female_ip_mean_tpm': female_ip.mean(),
        'male_ip_mean_tpm': male_ip.mean(),
        'ip_log2_male_over_female': np.log2((male_ip.mean() + 0.1) / (female_ip.mean() + 0.1)),
        'ip_welch_p': ip_p,
        'female_mean_log2_ip_over_input': female_te.mean(),
        'male_mean_log2_ip_over_input': male_te.mean(),
        'te_log2_male_over_female': male_te.mean() - female_te.mean(),
        'te_welch_p': te_p,
    })
results = pd.DataFrame(rows)
for column in ['input_welch_p', 'ip_welch_p', 'te_welch_p']:
    valid = results[column].notna()
    results.loc[valid, column.replace('_p', '_bh_q')] = multipletests(results.loc[valid, column], method='fdr_bh')[1]
results.to_csv(OUT / 'nociceptor_selected_gene_statistics.csv', index=False)
common = input_tpm.index.intersection(ip_tpm.index)
correlations = []
for sex in ['F', 'M']:
    for replicate in range(1, 5):
        input_values = input_tpm.loc[common, f'{sex}{replicate}-IN'].to_numpy(dtype=float)
        ip_values = ip_tpm.loc[common, f'{sex}{replicate}-IP'].to_numpy(dtype=float)
        correlations.append({'sample': f'{sex}{replicate}', 'spearman_input_vs_ip_rho': stats.spearmanr(input_values, ip_values).statistic, 'n_genes': len(common)})
pd.DataFrame(correlations).to_csv(OUT / 'nociceptor_input_ip_qc.csv', index=False)
print('INPUT SHAPE', input_tpm.shape, 'IP SHAPE', ip_tpm.shape, 'COMMON GENES', len(common))
print('\nINPUT/IP QC')
print(pd.DataFrame(correlations).to_string(index=False))
print('\nSELECTED GENES')
print(results.to_string(index=False))
