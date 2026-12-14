import json
from pathlib import Path

import pandas as pd

BASE = Path('/app/analysis/outputs/expression')
imatinib = pd.read_csv(BASE / 'GSE12211_hallmark_camera.csv')
cml = pd.read_csv(BASE / 'GSE5550_hallmark_camera.csv')
merged = imatinib[['gene_set', 'Direction', 'PValue', 'FDR']].merge(
    cml[['gene_set', 'Direction', 'PValue', 'FDR']],
    on='gene_set',
    suffixes=('_imatinib', '_CML'),
)
merged['opposite_direction'] = merged.Direction_imatinib != merged.Direction_CML
result = {
    'shared_sets': len(merged),
    'opposite_direction_all_sets': int(merged.opposite_direction.sum()),
    'same_direction_all_sets': int((~merged.opposite_direction).sum()),
    'fdr_overlap': [],
}
for fdr in [0.05, 0.1, 0.2]:
    both = merged[(merged.FDR_imatinib < fdr) & (merged.FDR_CML < fdr)]
    result['fdr_overlap'].append({
        'fdr': fdr,
        'significant_in_both': len(both),
        'opposite_direction_in_both': int(both.opposite_direction.sum()),
        'same_direction_in_both': int((~both.opposite_direction).sum()),
    })
result['sets'] = merged.to_dict(orient='records')
(BASE / 'hallmark_direction_concordance.json').write_text(json.dumps(result, indent=2))
print(json.dumps({k: v for k, v in result.items() if k != 'sets'}, indent=2))
