#!/usr/bin/env python3
import json,collections
C=json.load(open('/app/data/raw/clinvar_pkLR_20261208.json'))
H=[r for r in C if 'Pyruvate_kinase_hyperactivity' in (r.get('CLNDN') or '')]
print('HYPERACTIVITY_ROWS',len(H))
print('BY_SIG',collections.Counter(r.get('CLNSIG') for r in H).most_common())
print('IDS',[r['ID'] for r in H])
