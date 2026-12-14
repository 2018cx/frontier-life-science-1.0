import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path('/app')
DATA = ROOT / 'data' / 'depmap24q2'
OUT = ROOT / 'analysis' / 'depmap_outputs'
OUT.mkdir(parents=True, exist_ok=True)
GENES = [
    'PRMT5', 'MTAP', 'RB1', 'CDKN2A', 'TP53', 'PIK3CA', 'ERBB2', 'ESR1', 'PGR',
    'FOXA1', 'GATA3', 'E2F1', 'MCM2', 'PCNA', 'CDK4', 'CCND1', 'CCNE1', 'MDM2',
    'MDM4', 'CHEK1', 'WEE1', 'AURKA', 'KIF11', 'TOP2A', 'TUBB', 'PLK1', 'RRM2',
    'TYMS', 'CDC20', 'CDC6', 'CDCA5', 'KIAA0101', 'RPS2', 'RPL35A', 'GAPDH',
]
ESSENTIAL_CONTROLS = ['MCM2', 'PCNA', 'PLK1', 'RRM2', 'TYMS', 'CDC20', 'CDC6', 'CDCA5', 'KIAA0101', 'TOP2A']


def digest(path):
    hasher = hashlib.sha256()
    with open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            hasher.update(block)
    return hasher.hexdigest()


def gene_column(columns, gene):
    matches = [column for column in columns if re.match('^' + re.escape(gene) + r' \(\d+\)$', column)]
    if len(matches) != 1:
        raise ValueError(f'{gene}: expected one column, found {matches}')
    return matches[0]


def read_wide(filename, row_ids, genes):
    path = DATA / filename
    columns = list(pd.read_csv(path, nrows=0).columns)
    selected = [gene_column(columns, gene) for gene in genes if any(re.match('^' + re.escape(gene) + r' \(\d+\)$', column) for column in columns)]
    frame = pd.read_csv(path, usecols=['Unnamed: 0'] + selected, index_col=0)
    frame = frame.loc[frame.index.intersection(row_ids)].copy()
    frame.columns = [column.split(' (')[0] for column in frame.columns]
    frame.index.name = 'ModelID'
    return frame


def main():
    model = pd.read_csv(DATA / 'Model.csv', low_memory=False)
    breast = model[model['OncotreeLineage'].eq('Breast')].copy()
    breast_ids = set(breast['ModelID'])
    effects = read_wide('CRISPRGeneEffect.csv', breast_ids, GENES)
    expression = read_wide('OmicsExpressionProteinCodingGenesTPMLogp1.csv', breast_ids, GENES)
    copy_number = read_wide('OmicsAbsoluteCNGene.csv', breast_ids, GENES)
    screen_map = pd.read_csv(DATA / 'CRISPRScreenMap.csv')
    screen_map = screen_map[screen_map['ModelID'].isin(breast_ids)].copy()
    screen_effects = read_wide('ScreenGeneEffect.csv', set(screen_map['ScreenID']), GENES).rename_axis('ScreenID').reset_index()
    screen_effects = screen_effects.merge(screen_map, on='ScreenID', how='inner')
    screen_effects['Library'] = screen_effects['ScreenID'].str.split('.').str[1].str[:2]
    screen_effects.to_csv(OUT / 'breast_screen_effects.csv', index=False)

    mutation_columns = ['ModelID', 'HugoSymbol', 'Chrom', 'Pos', 'Ref', 'Alt', 'AF', 'VariantType', 'VariantInfo', 'DNAChange', 'ProteinChange', 'MolecularConsequence', 'VepImpact', 'LikelyLoF', 'TumorSuppressorHighImpact', 'Sift', 'Polyphen', 'AMClass', 'AMPathogenicity']
    mutation_frames = []
    for chunk in pd.read_csv(DATA / 'OmicsSomaticMutations.csv', usecols=mutation_columns, chunksize=200000, low_memory=False):
        selected = chunk[chunk['ModelID'].isin(breast_ids) & chunk['HugoSymbol'].isin(['RB1', 'MTAP', 'TP53', 'PIK3CA', 'ERBB2', 'CDKN2A'])]
        if len(selected):
            mutation_frames.append(selected)
    mutations = pd.concat(mutation_frames, ignore_index=True)
    mutations.to_csv(OUT / 'breast_mutations.csv', index=False)

    merged = breast.set_index('ModelID').join(effects.add_prefix('effect_'), how='left').join(expression.add_prefix('expr_'), how='left').join(copy_number.add_prefix('cn_'), how='left')
    merged['ER_status'] = merged['LegacySubSubtype'].map(lambda value: 'ER+' if isinstance(value, str) and value.startswith('ERpos_') else ('ER-' if isinstance(value, str) and value.startswith('ERneg_') else 'unknown'))
    merged['ER_pos'] = merged['ER_status'].map({'ER+': 1.0, 'ER-': 0.0})
    merged['invasive'] = merged['OncotreePrimaryDisease'].eq('Invasive Breast Carcinoma')

    rb1 = mutations[mutations['HugoSymbol'].eq('RB1')].copy()
    consequence = rb1['MolecularConsequence'].fillna('').astype(str)
    high_impact = rb1['VepImpact'].fillna('').astype(str).str.upper().eq('HIGH')
    likely_lof = rb1['LikelyLoF'].fillna(False).astype(bool)
    rb1['lof_call'] = high_impact | likely_lof
    lof_counts = rb1.groupby('ModelID')['lof_call'].sum()
    any_rb1_counts = mutations[mutations['HugoSymbol'].eq('RB1')].groupby('ModelID').size()
    merged['RB1_lof_n'] = merged.index.map(lof_counts).fillna(0).astype(int)
    merged['RB1_mutation_n'] = merged.index.map(any_rb1_counts).fillna(0).astype(int)
    merged['RB1_homdel'] = merged['cn_RB1'].le(0.5)
    merged['RB1_cnloss'] = merged['cn_RB1'].le(1.0)
    merged['RB1_onecopy_loss'] = merged['cn_RB1'].le(1.5)
    merged['RB1_def_strict'] = merged['RB1_homdel'] | (merged['RB1_lof_n'].ge(1) & merged['RB1_onecopy_loss']) | merged['RB1_lof_n'].ge(2)
    merged['RB1_def_broad'] = merged['RB1_cnloss'] | merged['RB1_lof_n'].ge(1)
    merged['RB1_def_cnonly'] = merged['RB1_cnloss']
    merged['RB1_def_mutonly'] = merged['RB1_lof_n'].ge(1)
    merged['RB1_status_known_strict'] = merged['RB1_def_strict'] | (merged['RB1_lof_n'].eq(0) & merged['cn_RB1'].ge(1.5))
    merged['MTAP_loss'] = merged['cn_MTAP'].le(1.0)
    merged['PRMT5_dependent_0.5'] = merged['effect_PRMT5'].lt(-0.5)
    merged['common_essential_mean'] = merged[['effect_' + gene for gene in ESSENTIAL_CONTROLS if 'effect_' + gene in merged]].mean(axis=1)
    merged['ESR1_log2tpm1'] = np.log2(merged['expr_ESR1'] + 1.0)
    merged['PGR_log2tpm1'] = np.log2(merged['expr_PGR'] + 1.0)

    er_known = merged[merged['ER_status'].isin(['ER+', 'ER-'])]
    midpoint = float(er_known.groupby('ER_status')['ESR1_log2tpm1'].median().mean())
    merged['ER_status_expression'] = np.where(merged['ESR1_log2tpm1'] >= midpoint, 'ER+', 'ER-')
    merged['ER_pos_expression'] = merged['ER_status_expression'].eq('ER+').astype(float)

    merged.reset_index().to_csv(OUT / 'breast_merged.csv', index=False)
    metadata = {
        'release': 'DepMap Public 24Q2',
        'figshare_article': 'https://api.figshare.com/v2/articles/25880521',
        'files': {name: {'sha256': digest(DATA / name), 'bytes': (DATA / name).stat().st_size} for name in ['Model.csv', 'CRISPRGeneEffect.csv', 'ScreenGeneEffect.csv', 'CRISPRScreenMap.csv', 'OmicsExpressionProteinCodingGenesTPMLogp1.csv', 'OmicsAbsoluteCNGene.csv', 'OmicsSomaticMutations.csv']},
        'breast_models': len(merged),
        'invasive_models': int(merged['invasive'].sum()),
        'curated_ER_counts_invasive': merged.loc[merged['invasive'], 'ER_status'].value_counts().to_dict(),
        'ESR1_expression_midpoint_log2tpm1': midpoint,
        'RB1_strict_counts_invasive': merged.loc[merged['invasive'], 'RB1_def_strict'].value_counts().to_dict(),
        'MTAP_loss_counts_invasive': merged.loc[merged['invasive'], 'MTAP_loss'].value_counts().to_dict(),
        'screen_effect_rows': len(screen_effects),
        'screen_libraries': screen_effects['Library'].value_counts().to_dict(),
        'selected_effect_genes': [gene for gene in GENES if 'effect_' + gene in merged],
        'essential_control_genes': ESSENTIAL_CONTROLS,
    }
    (OUT / 'metadata.json').write_text(json.dumps(metadata, indent=2) + '\n')
    print(json.dumps(metadata, indent=2))
    print('\nInvasive breast cross-tab:')
    print(pd.crosstab(merged.loc[merged['invasive'], 'ER_status'], merged.loc[merged['invasive'], 'RB1_def_strict'], margins=True).to_string())
    print('\nRB1 calls:')
    print(merged.loc[merged['invasive'], ['CellLineName', 'ER_status', 'cn_RB1', 'RB1_lof_n', 'RB1_mutation_n', 'RB1_def_strict', 'RB1_def_broad', 'cn_MTAP', 'effect_PRMT5']].sort_values('cn_RB1').to_string(index=False))


if __name__ == '__main__':
    main()
