#!/usr/bin/env python3
"""Recompute the headline values used in the report from saved result tables."""
from pathlib import Path
import json,pandas as pd
T=Path('/app/analysis/tables')
out=[]
def add(label,value):out.append(f'{label}\t{value}')
p=pd.read_csv(T/'IL4R_coloc_posteriors.csv').iloc[0]
add('primary_coloc_PPH3',p.PP_H3);add('primary_coloc_PPH4',p.PP_H4);add('primary_n',p.n_variants)
r=pd.read_csv(T/'IL4R_coloc_replication.csv');add('replication',r.to_json(orient='records'))
c=pd.read_csv(T/'IL4R_primary_lead_conditional_tests.csv');add('conditional',c.to_json(orient='records'))
s=json.load(open(T/'structure_summary.json'))
add('dupilumab_contacts',s['footprints_uniprot_4p5A']['dupilumab']);add('shared_IL4_IL13',s['shared_IL4_IL13_primary'])
o=pd.read_csv(T/'structure_footprint_overlap.csv');add('footprint_overlap',o.to_json(orient='records'))
x=pd.read_csv(T/'structure_superposition_competition.csv');add('steric',x.to_json(orient='records'))
h=pd.read_csv(T/'GSE140900_human_IL4_IL13_concordance.csv');add('human_mast',h.to_json(orient='records'))
m=pd.read_csv(T/'GSE140900_mouse_HDM_signature_reversal.csv');add('mouse_reversal',m.to_json(orient='records'))
e=pd.read_csv(T/'GSE113185_HBEC_IL4IL13_vs_IL6_specificity.csv');add('HBEC_specificity',e.to_json(orient='records'))
cs=pd.read_csv(T/'cross_species_IL4IL13_vs_IL4Ra_blockade.csv');add('cross_species',cs.to_json(orient='records'))
Path('/app/analysis/logs/final_key_numbers.txt').write_text('\n'.join(out)+'\n')
print('\n'.join(out))
