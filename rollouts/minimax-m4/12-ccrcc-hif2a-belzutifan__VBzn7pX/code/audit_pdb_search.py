#!/usr/bin/env python3
import json
from pathlib import Path
r=Path('/app/analysis/rcsb')
human={x['identifier'] for x in json.load(open(r/'human_EPAS1.json'))['result_set']}
lig={x['identifier'] for x in json.load(open(r/'ligand_72Q.json'))['result_set']}
print('RCSB experimental entries mapped to human EPAS1 UniProt Q99814:',len(human))
print(','.join(sorted(human)))
print('RCSB experimental entries containing ligand component 72Q (belzutifan):',len(lig))
print(','.join(sorted(lig)))
print('intersection_human_EPAS1_and_72Q:',sorted(human & lig))
print('intersection_count:',len(human & lig))
