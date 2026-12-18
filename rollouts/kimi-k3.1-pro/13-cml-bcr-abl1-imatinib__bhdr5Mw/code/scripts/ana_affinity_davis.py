"""Recompute imatinib selectivity directly from original supplementary Table 4.

Davis Supplementary Table 4 is the 442-row assay-by-assay binding matrix. Its
source caption (kinome_source_landing.txt) explicitly defines blanks as tested
but weak/not detected, NOT untested. Do not use only non-null rows as denominator.
"""
import json
from pathlib import Path
import pandas as pd
ROOT = Path('/app')
table = pd.read_excel(ROOT / 'analysis/data/davis_supplement_S5.xls')
assert len(table) == 442
value = pd.to_numeric(table['Imatinib'], errors='coerce')
records = table.loc[value.notna(), ['Entrez Gene Symbol', 'Kinase']].copy()
records['Kd_nM'] = value[value.notna()].to_numpy()
records = records.rename(columns={'Entrez Gene Symbol': 'Entrez_Gene_Symbol'})
assert records['Kd_nM'].notna().sum() == 53
assert len(records) == 53
assert not records['Kinase'].str.contains('BCR', na=False).any()
records.to_csv(ROOT / 'analysis/data/imatinib_davis_measured.csv', index=False)
out = {
    'panel_assays': len(table),
    'potent_binders_500pM': int((records.Kd_nM < 0.5).sum()),
    'binders_below_100nM': int((records.Kd_nM < 100).sum()),
    'S_100nM': float((records.Kd_nM < 100).sum()/len(table)),
    'S_300nM_source_equivalent': float((records.Kd_nM < 300).sum()/len(table)),
    'S_3uM_source_equivalent': float((records.Kd_nM < 3000).sum()/len(table)),
    'numeric_Kd_rows': len(records),
    'numeric_Kd_gene_symbols': records.Entrez_Gene_Symbol.nunique(),
    'weak_or_undetected_rows': int(value.isna().sum()),
    'BCR_ABL1_fusion_construct_assays': int(table.Kinase.str.contains('BCR', na=False).sum()),
    'WT_nonphosphorylated_Kd_nM': float(records.loc[records.Kinase == 'ABL1-nonphosphorylated', 'Kd_nM'].iloc[0]),
    'WT_phosphorylated_Kd_nM': float(records.loc[records.Kinase == 'ABL1-phosphorylated', 'Kd_nM'].iloc[0]),
    'phosphorylation_affinity_ratio': 21.0/1.1,
    'hits_below_100nM': records.loc[records.Kd_nM < 100, ['Kinase', 'Kd_nM']].to_dict('records'),
    'T315I_results': table.loc[table.Kinase.str.contains('T315I', na=False), ['Kinase', 'Imatinib']].to_dict('records'),
}
json.dump(out, open(ROOT / 'analysis/data/davis_selectivity_summary.json', 'w'), indent=2)
for key, val in out.items():
    if key != 'hits_below_100nM': print(f'{key}: {val}')
print('HITS_BELOW_100nM')
print(records.loc[records.Kd_nM < 100, ['Kinase', 'Kd_nM']].sort_values('Kd_nM').to_string(index=False))
