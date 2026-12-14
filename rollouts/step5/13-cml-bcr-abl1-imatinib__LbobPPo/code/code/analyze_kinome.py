import json
import pathlib

import pandas as pd


DATA = pathlib.Path('/app/data/kinome')
OUT = pathlib.Path('/app/analysis/outputs/kinome')
TABLE = DATA / '41587_2011_BFnbt1990_MOESM5_ESM.xls'
ANNOTATION = DATA / '41587_2011_BFnbt1990_MOESM3_ESM.xls'


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    measurements = pd.read_excel(TABLE)
    annotation = pd.read_excel(ANNOTATION)
    if not measurements['Kinase'].equals(annotation['Kinase']):
        raise ValueError('Kinase rows differ between measurement and annotation tables')
    panel = measurements.merge(annotation[['Kinase', 'Mutant', 'Kinase Group']], on='Kinase', validate='one_to_one')
    imatinib = panel[['Entrez Gene Symbol', 'Kinase', 'Mutant', 'Kinase Group', 'Imatinib']].copy()
    imatinib.to_csv(OUT / 'imatinib_442_kinases.csv', index=False)
    threshold_rows = []
    for subset_name, subset in [('all_442', panel), ('nonmutant_388', panel[panel['Mutant'] == 'NO'])]:
        for threshold in [10, 100, 300, 1000, 3000, 10000]:
            hits = int((subset['Imatinib'] <= threshold).sum())
            threshold_rows.append({
                'subset': subset_name,
                'threshold_nM': threshold,
                'kinases_tested': len(subset),
                'kinases_with_Kd_le_threshold': hits,
                'fraction': hits / len(subset),
            })
    thresholds = pd.DataFrame(threshold_rows)
    thresholds.to_csv(OUT / 'selectivity_thresholds.csv', index=False)
    nonmutant = panel[panel['Mutant'] == 'NO'].copy()
    nonmutant['rank'] = nonmutant['Imatinib'].rank(method='min')
    abl_nonphos = nonmutant[nonmutant['Kinase'] == 'ABL1-nonphosphorylated'].iloc[0]
    abl_phos = nonmutant[nonmutant['Kinase'] == 'ABL1-phosphorylated'].iloc[0]
    top = nonmutant.sort_values('Imatinib').head(20)
    selected_genes = ['ABL1', 'ABL2', 'DDR1', 'DDR2', 'KIT', 'PDGFRA', 'PDGFRB', 'CSF1R', 'LCK', 'SRC', 'FYN', 'LYN', 'YES1']
    selected = nonmutant[nonmutant['Entrez Gene Symbol'].isin(selected_genes)].sort_values('Imatinib')
    bcr_rows = panel[panel.astype(str).apply(lambda row: row.str.contains('BCR', case=False).any(), axis=1)]
    result = {
        'source_file': TABLE.name,
        'panel_rows': len(panel),
        'nonmutant_rows': len(nonmutant),
        'mutant_rows': int((panel['Mutant'] == 'YES').sum()),
        'imatinib_numeric_Kd_rows': int(panel['Imatinib'].notna().sum()),
        'ABL1_nonphosphorylated_Kd_nM': float(abl_nonphos['Imatinib']),
        'ABL1_phosphorylated_Kd_nM': float(abl_phos['Imatinib']),
        'phosphorylated_to_nonphosphorylated_Kd_ratio': float(abl_phos['Imatinib'] / abl_nonphos['Imatinib']),
        'ABL1_nonphosphorylated_rank_among_nonmutant': int(abl_nonphos['rank']),
        'ABL1_phosphorylated_rank_among_nonmutant': int(abl_phos['rank']),
        'DDR1_Kd_nM': float(nonmutant.loc[nonmutant['Entrez Gene Symbol'] == 'DDR1', 'Imatinib'].iloc[0]),
        'DDR1_to_ABL1_nonphosphorylated_Kd_ratio': float(nonmutant.loc[nonmutant['Entrez Gene Symbol'] == 'DDR1', 'Imatinib'].iloc[0] / abl_nonphos['Imatinib']),
        'BCR_rows_in_panel': len(bcr_rows),
        'thresholds': threshold_rows,
        'top_nonmutant_binders': top[['Entrez Gene Symbol', 'Kinase', 'Imatinib', 'rank']].to_dict(orient='records'),
        'selected_targets': selected[['Entrez Gene Symbol', 'Kinase', 'Imatinib', 'rank']].to_dict(orient='records'),
    }
    (OUT / 'summary.json').write_text(json.dumps(result, indent=2))
    print(json.dumps(result, indent=2), flush=True)


if __name__ == '__main__':
    main()
