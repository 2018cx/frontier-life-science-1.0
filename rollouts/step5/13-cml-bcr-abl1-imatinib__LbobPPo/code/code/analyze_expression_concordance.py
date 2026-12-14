import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

BASE = Path('/app/analysis/outputs/expression')
imatinib = pd.read_csv(BASE / 'GSE12211_limma.csv')
cml = pd.read_csv(BASE / 'GSE5550_limma.csv')
merged = imatinib[['gene', 'logFC', 'P.Value', 'adj.P.Val']].merge(
    cml[['gene', 'logFC', 'P.Value', 'adj.P.Val']],
    on='gene',
    suffixes=('_imatinib', '_CML'),
)

result = {
    'genes_tested_imatinib': len(imatinib),
    'genes_tested_CML': len(cml),
    'overlapping_genes': len(merged),
    'spearman_log2FC': float(spearmanr(merged.logFC_imatinib, merged.logFC_CML).statistic),
    'spearman_p': float(spearmanr(merged.logFC_imatinib, merged.logFC_CML).pvalue),
    'pearson_log2FC': float(pearsonr(merged.logFC_imatinib, merged.logFC_CML).statistic),
    'pearson_p': float(pearsonr(merged.logFC_imatinib, merged.logFC_CML).pvalue),
    'fdr_overlap': [],
}
for fdr in [0.05, 0.1, 0.2]:
    both = merged[(merged['adj.P.Val_imatinib'] < fdr) & (merged['adj.P.Val_CML'] < fdr)]
    opposite = np.sign(both.logFC_imatinib) == -np.sign(both.logFC_CML)
    result['fdr_overlap'].append({
        'fdr': fdr,
        'imatinib_significant': int((merged['adj.P.Val_imatinib'] < fdr).sum()),
        'CML_significant': int((merged['adj.P.Val_CML'] < fdr).sum()),
        'significant_in_both': len(both),
        'opposite_direction_in_both': int(opposite.sum()),
        'opposite_direction_fraction': float(opposite.mean()) if len(both) else None,
    })
for fdr in [0.05, 0.1, 0.2]:
    for effect in [0.0, 0.5, 1.0]:
        both = merged[
            (merged['adj.P.Val_imatinib'] < fdr)
            & (merged['adj.P.Val_CML'] < fdr)
            & (merged.logFC_imatinib.abs() >= effect)
            & (merged.logFC_CML.abs() >= effect)
        ]
        opposite = np.sign(both.logFC_imatinib) == -np.sign(both.logFC_CML)
        result['fdr_overlap'].append({
            'fdr': fdr,
            'minimum_abs_log2FC': effect,
            'significant_in_both': len(both),
            'opposite_direction_in_both': int(opposite.sum()),
            'opposite_direction_fraction': float(opposite.mean()) if len(both) else None,
        })
(BASE / 'expression_concordance.json').write_text(json.dumps(result, indent=2))
print(json.dumps(result, indent=2))
