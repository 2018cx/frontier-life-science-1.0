"""Lightweight numeric/provenance audit of specifically quoted report quantities."""
from pathlib import Path
import csv
import hashlib
import json
import zipfile

import pandas as pd

root = Path('/app')
report = (root / 'proof/report.md').read_text()
values = []
for x in ['rs761926', 'rs2295475', 'rs12621192', 'rs1366817']:
    row = next(row for row in csv.DictReader((root / 'analysis/tables/urate_XDH_final.tsv').open(), delimiter='\t') if row['MarkerName'] == x)
    values.append(f"{x}: beta {row['beta']} SE {row['se']} P_gc {row['p_gc']} Bonferroni={float(row['p_gc'])*84:.15g}")
for path in ['3bdj.cif', '8j79.cif', 'GSE312908_TPM_fetch.gz', 'pubchem_identity_oxypurinol.json']:
    assert (root / 'data/raw' / path).is_file()
for strain, path in [('NOD', 'GSE312908_SupplementaryTable5_NODat2h_RNA.xlsx'), ('DBA', 'GSE312908_SupplementaryTable7_DBAat2h_RNA.xlsx')]:
    frame = pd.read_excel(root / 'data/raw' / path)
    print(strain, frame[frame.geneID.isin(['Il1b', 'Cxcl2', 'Nlrp3', 'Xdh'])][['geneID', 'log2FoldChange', 'padj']].to_string(index=False))
values.extend([
    'Final output size: ' + str((root / 'proof/report.md').stat().st_size) + ' bytes',
    'Complete causal chain not established quote present: ' + str('complete causal chain is not established' in report),
    'Incorrect transient coordinate removed: ' + str('33 kb' not in report),
    'Inferred whole-chain significance absent: ' + str('chemotype perturbation' not in report),
    'Malformatted old arithmetic absent: ' + str('0.0337971693983606' not in report),
    'Archive lead raw p product: ' + str(float(next(csv.DictReader((root / 'analysis/tables/urate_XDH_final.tsv').open(), delimiter='\t'))['p_gc']) * 84),
])
(root / 'analysis/logs/report_validation.txt').write_text('\n'.join(values) + '\n')
print('\n'.join(values))
