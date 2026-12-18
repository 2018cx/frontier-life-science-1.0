from pathlib import Path
import gzip, json, csv
import pandas as pd
ROOT = Path('/app')
# Only the relevant qPCR ratio row is evaluated; normal controls are 'n.a.', not zero.
rows = [line for line in gzip.open(ROOT/'analysis/data/GSE5550_series_matrix.txt.gz', 'rt') if line.startswith('!Sample_characteristics_ch1') and 'bcr-abl/G6PDH' in line]
fields = next(csv.reader(rows, delimiter='\t'))
values = [v.strip('"').split('\t')[-1] for v in fields[1:]]
assert len(values[8:]) == 9
print('CP_QPCR_RATIOS_PERCENT', [float(v) for v in values[8:]])
print('CONTROLS_N_AND_METADATA', len(values[:8]), sorted(set(values[:8])))
# Provenance: do not label K562/chronic-phase without data support.
models = pd.read_csv(ROOT/'analysis/data/DepMap23Q2_Model.csv')
print('K562_PROVENANCE', models.loc[models.ModelID=='ACH-000551', ['ModelID','DepmapModelType','LegacySubSubtype','SampleCollectionSite','OncotreeSubtype']].to_dict('records'))
for release in ['23Q2','24Q2']:
    fusions = pd.read_csv(ROOT/f'analysis/data/DepMap{release}_OmicsFusionFiltered.csv')
    fusions = fusions.loc[fusions.FusionName.eq('BCR--ABL1')]
    k562 = fusions.loc[fusions.ModelID.eq('ACH-000551')].iloc[0]
    print('FUSION_RELEASE', release, 'CALLS', len(fusions), 'GENE_DIRECTION', 'BCR (chr22) -> ABL1 (chr9)', 'K562_JUNCTION', k562.JunctionReadCount, 'K562_SPANNING', k562.SpanningFragCount)
    effect = pd.read_csv(ROOT/f'analysis/data/DepMap{release}_CRISPRGeneEffect.csv', index_col=0)
    print('K562_EFFECTS', release, effect.loc['ACH-000551', ['ABL1 (25)','BCR (613)','ABL2 (27)','FYN (2534)','SRC (6714)']].to_dict())
# Original assay caption constrains interpretation of blanks.
text = (ROOT/'analysis/data/kinome_source_landing.txt').read_text()
ix = text.index('Binding results (Kd')
print('AFFINITY_CAPTION', text[ix:ix+350])
