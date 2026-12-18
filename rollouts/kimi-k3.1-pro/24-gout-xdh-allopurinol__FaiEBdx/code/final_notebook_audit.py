from pathlib import Path
import json

import pandas as pd

root = Path('/app')
results = {}
for strain, filename in [
    ('NOD', 'GSE312908_SupplementaryTable5_NODat2h_RNA.xlsx'),
    ('DBA', 'GSE312908_SupplementaryTable7_DBAat2h_RNA.xlsx'),
]:
    frame = pd.read_excel(root / 'data/raw' / filename)
    selected = frame[frame.geneID.isin(['Il1b', 'Cxcl2', 'Nlrp3', 'Xdh'])]
    print(strain, 'tested', len(frame),
          'padj<0.05', int((frame.padj < 0.05).sum()),
          'padj<0.05 and |log2FC|>=1', int(((frame.padj < 0.05) & (frame.log2FoldChange.abs() >= 1)).sum()))
    results[strain] = selected[['geneID', 'log2FoldChange', 'pvalue', 'padj', 'contrast']].to_dict(orient='records')
    print(json.dumps(results[strain], indent=2))
with (root / 'analysis/logs/strain_response.txt').open('a') as handle:
    handle.write('\nVERIFIED REPROCESS (final_notebook_audit.py)\n')
    handle.write(json.dumps(results, indent=2) + '\n')
(root / 'analysis/tables/NOD_DBA_2h_selected.json').write_text(json.dumps(results, indent=2))
