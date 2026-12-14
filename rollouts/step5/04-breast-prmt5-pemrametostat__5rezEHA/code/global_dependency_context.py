import json
import re
from pathlib import Path

import pandas as pd


DATA = Path('/app/data/depmap24q2')
OUT = Path('/app/analysis/depmap_outputs')
model = pd.read_csv(DATA / 'Model.csv', low_memory=False)
breast_ids = set(model.loc[model['OncotreeLineage'].eq('Breast'), 'ModelID'])
genes = ['PRMT5', 'MTAP', 'MCM2', 'PCNA', 'PLK1', 'RRM2', 'TYMS', 'CDC20', 'CDC6', 'CDCA5', 'TOP2A']
header = pd.read_csv(DATA / 'CRISPRGeneEffect.csv', nrows=0).columns
columns = ['Unnamed: 0']
for gene in genes:
    matches = [column for column in header if re.match('^' + gene + r' \(\d+\)$', column)]
    if len(matches) != 1:
        raise ValueError((gene, matches))
    columns.append(matches[0])
effects = pd.read_csv(DATA / 'CRISPRGeneEffect.csv', usecols=columns, index_col=0)
effects.columns = [column.split(' (')[0] for column in effects.columns]
result = {}
for population, frame in [('all_CRISPR_models', effects), ('all_breast_models', effects.loc[effects.index.isin(breast_ids)])]:
    result[population] = {'n_models': len(frame)}
    for gene in genes:
        values = frame[gene].dropna()
        result[population][gene] = {
            'n': len(values),
            'mean': float(values.mean()),
            'median': float(values.median()),
            'fraction_effect_lt_minus_0.5': float((values < -0.5).mean()),
        }
(OUT / 'global_dependency_context.json').write_text(json.dumps(result, indent=2) + '\n')
print(json.dumps(result, indent=2))
